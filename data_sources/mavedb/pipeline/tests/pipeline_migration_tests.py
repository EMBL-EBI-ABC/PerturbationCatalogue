"""Migrate real schema-1 filesystem structures without refitting or data loss."""

from __future__ import annotations

import fcntl
import json
import os
from pathlib import Path
import sys
import uuid
from unittest.mock import patch

import pytest

from data_sources.mavedb.scripts import migrate_pipeline_outputs as migration
from data_sources.mavedb.scripts._pipeline_cache import (
    CacheError,
    ResultStore,
    file_identity,
)


class LegacyOutputs:
    """Write legacy records directly; current ResultStore must never seed fixtures."""

    def __init__(self, root: Path):
        self.root = root
        self.directory = root / ".pipeline"
        self.directory.mkdir()
        (self.directory / "run.lock").touch()
        self.state = {"schema_version": 1, "results": {}, "pending": {}}
        self.save()

    def save(self):
        (self.directory / "state.json").write_text(
            json.dumps(self.state, sort_keys=True)
        )

    def result(
        self, stage: str, files: dict[str, str], *, created: str = "2026-11-17"
    ) -> Path:
        generation = uuid.uuid4().hex
        relative = Path(".pipeline/results") / stage / generation
        source = self.root / relative
        source.mkdir(parents=True)
        for name, content in files.items():
            destination = source / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text(content)
        manifest = {
            "schema_version": 1,
            "status": "completed",
            "stage": stage,
            "generation": generation,
            "created_at": created,
            "settings": {"model": "original"},
            "inputs": {"upstream": {"bytes": 1, "sha256": "f" * 64}},
            "implementation": {"old_code": "unchanged provenance"},
            "outputs": {name: file_identity(source / name) for name in files},
        }
        path = source / migration.LEGACY_MANIFEST
        path.write_text(json.dumps(manifest, sort_keys=True))
        self.state["results"][stage] = {
            "path": relative.as_posix(),
            "manifest": file_identity(path),
        }
        self.save()
        return source

    def publish(self, relative: str, source: Path):
        destination = self.root / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.symlink_to(
            os.path.relpath(source, destination.parent), target_is_directory=True
        )


@pytest.fixture
def legacy(tmp_path: Path) -> LegacyOutputs:
    return LegacyOutputs(tmp_path)


def _snapshot(directory: Path) -> dict[str, bytes | str]:
    return {
        path.relative_to(directory).as_posix(): (
            os.readlink(path) if path.is_symlink() else path.read_bytes()
        )
        for path in directory.rglob("*")
        if path.is_symlink() or path.is_file()
    }


def test_dry_run_has_byte_estimate_and_never_mutates_outputs(legacy):
    source = legacy.result(
        "process", {"scores.tsv": "scores\n", "metadata.tsv": "meta\n"}
    )
    legacy.publish("processed", source)
    before = _snapshot(legacy.directory)
    report = migration.migrate_outputs(legacy.root)
    assert report["status"] == "dry-run"
    assert report["selected"] == {"process": "processed"}
    assert report["bytes_to_copy"] == len(b"scores\nmeta\n")
    assert not (legacy.root / migration.STATE).exists()
    assert (legacy.root / "processed").is_symlink()
    assert _snapshot(legacy.directory) == before


def test_apply_preserves_scientific_bytes_and_verifies_direct_store(legacy):
    source = legacy.result(
        "process", {"scores.tsv": "score\n1\n", "metadata.tsv": "metadata\n"}
    )
    scientific = (source / "scores.tsv").read_bytes()
    legacy.publish("processed", source)
    before = _snapshot(legacy.directory)
    report = migration.migrate_outputs(legacy.root, apply=True, verify=True)
    assert report["status"] == "applied"
    assert _snapshot(legacy.directory) == before
    assert not (legacy.root / "processed").is_symlink()
    assert (legacy.root / "processed/scores.tsv").read_bytes() == scientific
    record = ResultStore(legacy.root).record("process")
    assert record["settings"] == {"model": "original"}
    assert record["implementation"] == {"old_code": "unchanged provenance"}
    assert ResultStore(legacy.root).get("process") == legacy.root / "processed"
    assert not (legacy.root / "processed" / migration.LEGACY_MANIFEST).exists()
    migration.migrate_outputs(legacy.root, remove_legacy=True)
    assert not legacy.directory.exists()
    assert ResultStore(legacy.root).get("process") == legacy.root / "processed"


@pytest.mark.parametrize(
    "damage", ["content", "extra", "missing", "manifest", "escape"]
)
def test_damaged_legacy_result_stops_before_any_promotion(legacy, damage):
    source = legacy.result("process", {"scores.tsv": "original"})
    if damage == "content":
        (source / "scores.tsv").write_text("changed")
    elif damage == "extra":
        (source / "extra.tsv").write_text("not recorded")
    elif damage == "missing":
        (source / "scores.tsv").unlink()
    elif damage == "manifest":
        (source / migration.LEGACY_MANIFEST).write_text("{}")
    else:
        legacy.state["results"]["process"]["path"] = "../escape"
        legacy.save()
    before = _snapshot(legacy.directory)
    with pytest.raises((CacheError, OSError)):
        migration.migrate_outputs(legacy.root, apply=True)
    assert not (legacy.root / migration.STATE).exists()
    assert _snapshot(legacy.directory) == before


def _plan(legacy, attempt, *, label, created):
    return legacy.result(
        f"gmm-plan-{attempt}",
        {"batch_plan.json": json.dumps({"plan": label}), "code/frozen.py": label},
        created=created,
    )


def _batch(legacy, attempt, plan):
    return legacy.result(
        f"gmm-batch-{attempt}-1",
        {
            "summary.json": json.dumps(
                {"plan": file_identity(plan / "batch_plan.json"), "batch_index": 1}
            ),
            "maves/modes/score1.tsv": "fitted values\n",
        },
    )


@pytest.mark.parametrize("pending", [True, False])
def test_selects_pending_attempt_or_matching_active_fit_plan(legacy, pending):
    first, second, third = (uuid.uuid4().hex for _ in range(3))
    plan1 = _plan(legacy, first, label="active", created="2026-11-15")
    plan2 = _plan(legacy, second, label="pending", created="2026-11-16")
    _plan(legacy, third, label="latest unrelated", created="2026-11-17")
    _batch(legacy, first, plan1)
    _batch(legacy, second, plan2)
    legacy.result(
        "gmm",
        {
            "batch_plan.json": (plan1 / "batch_plan.json").read_text(),
            "completion.json": "{}",
        },
    )
    if pending:
        legacy.state["pending"]["gmm"] = second
        legacy.save()
    chosen = second if pending else first
    report = migration.migrate_outputs(legacy.root, apply=True, verify=True)
    state = json.loads((legacy.root / migration.STATE).read_text())
    assert f"gmm-plan-{chosen}" in state["results"]
    assert f"gmm-batch-{chosen}-1" in state["results"]
    assert len(state["results"]) == 3
    assert (legacy.root / "gmm-plan/code/frozen.py").read_text() == (
        "pending" if pending else "active"
    )
    assert state["pending"] == ({"gmm": second} if pending else {})
    assert len(report["skipped_keys"]) == 3
    assert len(report["retained_legacy_history"]) == 3
    migration.migrate_outputs(legacy.root, remove_legacy=True)
    assert ResultStore(legacy.root).get(f"gmm-batch-{chosen}-1") is not None


def test_latest_plan_is_fallback_without_pending_or_active_collection(legacy):
    first, second = uuid.uuid4().hex, uuid.uuid4().hex
    _plan(legacy, first, label="old", created="2026-11-15")
    _plan(legacy, second, label="new", created="2026-11-16")
    report = migration.migrate_outputs(legacy.root, apply=True)
    assert report["selected"] == {f"gmm-plan-{second}": "gmm-plan"}


def test_pending_batches_require_their_saved_plan(legacy):
    attempt = uuid.uuid4().hex
    plan = _plan(legacy, attempt, label="missing soon", created="2026-11-17")
    _batch(legacy, attempt, plan)
    del legacy.state["results"][f"gmm-plan-{attempt}"]
    legacy.state["pending"]["gmm"] = attempt
    legacy.save()
    with pytest.raises(CacheError, match="no saved plan"):
        migration.migrate_outputs(legacy.root, apply=True)


def test_unregistered_fitted_package_is_preserved_and_verified(legacy):
    package = legacy.root / "gmm"
    (package / "maves/modes/merged").mkdir(parents=True)
    (package / "completion.json").write_text('{"scientific": "original completion"}')
    (package / "maves/modes/merged/score.tsv").write_text("real fitted values\n")
    before = _snapshot(package)
    report = migration.migrate_outputs(legacy.root, apply=True, verify=True)
    assert report["unregistered_publications"] == ["gmm"]
    assert _snapshot(package) == before
    assert json.loads((legacy.root / migration.STATE).read_text())["results"] == {}
    (package / "completion.json").write_text("changed after migration")
    with pytest.raises(CacheError, match="Unregistered publication"):
        migration.migrate_outputs(legacy.root, remove_legacy=True)
    assert legacy.directory.exists()


def test_partial_run_keeps_pending_batches_and_unregistered_materialized_fit(legacy):
    raw = legacy.result(
        "ingest", {"manifest.json": "{}", "mavedb_dump/main.json": "[]"}
    )
    legacy.publish("ingest/current", raw)
    older_taxonomy = legacy.result("taxonomy", {"taxcat.dmp": "older taxonomy"})
    legacy.publish("references/taxonomy", older_taxonomy)
    legacy.result("taxonomy", {"taxcat.dmp": "active taxonomy"})
    attempt = uuid.uuid4().hex
    plan = _plan(legacy, attempt, label="pending", created="2026-11-17")
    _batch(legacy, attempt, plan)
    legacy.state["pending"]["gmm"] = attempt
    legacy.save()
    package = legacy.root / "gmm"
    package.mkdir()
    for name, value in {
        "completion.json": '{"original": "scientific completion"}',
        "batch_plan.json": '{"original": "scientific plan"}',
        migration.LEGACY_MANIFEST: '{"original": "copied registry metadata"}',
    }.items():
        (package / name).write_text(value)
    scientific = _snapshot(package)
    report = migration.migrate_outputs(legacy.root, apply=True, verify=True)
    assert report["unregistered_publications"] == ["gmm"]
    migration.migrate_outputs(legacy.root, remove_legacy=True)
    assert _snapshot(package) == scientific
    store = ResultStore(legacy.root)
    assert store.pending("gmm") == attempt
    assert store.get(f"gmm-plan-{attempt}") == legacy.root / "gmm-plan"
    assert store.get(f"gmm-batch-{attempt}-1") == legacy.root / "gmm-batches/batch1"
    assert store.get("merge") is None
    assert not any(path.is_symlink() for path in legacy.root.rglob("*"))


def test_target_parent_symlink_never_writes_into_legacy_data(legacy):
    legacy.result("taxonomy", {"taxcat.dmp": "registered"})
    parent = legacy.directory / "external-parent"
    parent.mkdir()
    (legacy.root / "references").symlink_to(parent, target_is_directory=True)
    with pytest.raises(CacheError, match="Publication parent is a symbolic link"):
        migration.migrate_outputs(legacy.root, apply=True)
    assert not (parent / "taxonomy").exists()


def test_unregistered_legacy_links_and_old_table_alias_are_materialized(legacy):
    source = legacy.result("unregistered", {"score.tsv": "fit\n"})
    del legacy.state["results"]["unregistered"]
    legacy.save()
    legacy.publish("compatibility", source)
    legacy.publish("custom-output", source)
    report = migration.migrate_outputs(legacy.root, apply=True, verify=True)
    assert set(report["unregistered_publications"]) == {"tables", "custom-output"}
    assert not (legacy.root / "compatibility").is_symlink()
    assert not (legacy.root / "custom-output").is_symlink()
    assert (legacy.root / "tables/score.tsv").read_text() == "fit\n"
    migration.migrate_outputs(legacy.root, remove_legacy=True)
    assert (legacy.root / "custom-output/score.tsv").read_text() == "fit\n"


def test_stale_published_link_does_not_replace_active_registered_snapshot(legacy):
    old = legacy.result("taxonomy", {"taxcat.dmp": "old taxonomy\n"})
    legacy.publish("references/taxonomy", old)
    legacy.result("taxonomy", {"taxcat.dmp": "active new taxonomy\n"})
    report = migration.migrate_outputs(legacy.root, apply=True)
    assert (
        legacy.root / "references/taxonomy/taxcat.dmp"
    ).read_text() == "active new taxonomy\n"
    assert any("Stale published snapshot" in warning for warning in report["warnings"])
    assert old.exists()


def test_conflicting_materialized_publication_is_never_overwritten(legacy):
    legacy.result("taxonomy", {"taxcat.dmp": "registered new taxonomy\n"})
    publication = legacy.root / "references/taxonomy"
    publication.mkdir(parents=True)
    (publication / "taxcat.dmp").write_text("only copy of older taxonomy\n")
    with pytest.raises(CacheError, match="Ordinary publication conflicts"):
        migration.migrate_outputs(legacy.root, apply=True)
    assert (publication / "taxcat.dmp").read_text() == "only copy of older taxonomy\n"
    assert not (legacy.root / migration.STATE).exists()


def test_ingest_current_becomes_real_leaf_without_removing_older_archives(legacy):
    source = legacy.result(
        "ingest", {"manifest.json": "{}", "mavedb_dump/main.json": "[]"}
    )
    legacy.publish("ingest/current", source)
    old = legacy.root / "ingest/sha256-original"
    old.mkdir()
    (old / "source.txt").write_text("historical raw archive")
    migration.migrate_outputs(legacy.root, apply=True, remove_legacy=True)
    assert (legacy.root / "ingest/current").is_dir()
    assert not (legacy.root / "ingest/current").is_symlink()
    assert (old / "source.txt").read_text() == "historical raw archive"


def test_cleanup_refuses_changed_state_or_unmaterialized_new_link(legacy):
    source = legacy.result("process", {"scores.tsv": "score\n"})
    migration.migrate_outputs(legacy.root, apply=True)
    legacy.publish("new-dependency", source)
    with pytest.raises(CacheError, match="Visible links still depend"):
        migration.migrate_outputs(legacy.root, remove_legacy=True)
    (legacy.root / "new-dependency").unlink()
    state = json.loads((legacy.root / migration.STATE).read_text())
    state["pending"]["gmm"] = uuid.uuid4().hex
    (legacy.root / migration.STATE).write_text(json.dumps(state))
    with pytest.raises(CacheError, match="state changed"):
        migration.migrate_outputs(legacy.root, remove_legacy=True)
    assert legacy.directory.exists()


@pytest.mark.parametrize("change", ["pending", "new_batch"])
def test_cleanup_refuses_new_legacy_work_after_migration(legacy, change):
    legacy.result("process", {"scores.tsv": "canonical score\n"})
    migration.migrate_outputs(legacy.root, apply=True)
    attempt = uuid.uuid4().hex
    if change == "pending":
        legacy.state["pending"]["gmm"] = attempt
        legacy.save()
    else:
        legacy.result(
            f"gmm-batch-{attempt}-1",
            {"summary.json": "{}", "score1.tsv": "new expensive fitting result\n"},
        )
    before = _snapshot(legacy.directory)
    with pytest.raises(CacheError, match="Legacy pipeline state changed"):
        migration.migrate_outputs(legacy.root, remove_legacy=True)
    assert legacy.directory.is_dir()
    assert _snapshot(legacy.directory) == before


@pytest.mark.parametrize("lock", [".pipeline/run.lock", ".pipeline-run.lock"])
def test_both_old_and_new_writer_locks_block_migration(legacy, lock):
    with (legacy.root / lock).open("a+") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with pytest.raises(CacheError, match="Another workflow"):
            migration.migrate_outputs(legacy.root, apply=True)
    assert not (legacy.root / migration.STATE).exists()


def test_failed_promotion_restores_materialized_data_links_and_state(legacy):
    source = legacy.result("process", {"scores.tsv": "canonical score\n"})
    legacy.publish("processed", source)
    package = legacy.root / "gmm"
    package.mkdir()
    (package / "completion.json").write_text("only original fit package")
    original_replace = os.replace

    def fail_state(source, destination):
        if Path(destination) == legacy.root / migration.STATE:
            raise OSError("simulated state promotion failure")
        return original_replace(source, destination)

    with patch.object(migration.os, "replace", side_effect=fail_state):
        with pytest.raises(OSError, match="simulated"):
            migration.migrate_outputs(legacy.root, apply=True)
    assert (legacy.root / "processed").is_symlink()
    assert (package / "completion.json").read_text() == "only original fit package"
    assert not (legacy.root / migration.STATE).exists()
    assert not (legacy.root / migration.RECEIPT).exists()


def test_failed_rollback_retains_sole_original_backup_with_recovery_path(legacy):
    package = legacy.root / "gmm"
    package.mkdir()
    (package / "completion.json").write_text("only original fit package")
    original_replace = os.replace

    def fail_promotion_and_restore(source, destination):
        if Path(destination) == legacy.root / migration.STATE:
            raise OSError("state promotion failure")
        if Path(destination) == package and "backups" in Path(source).parts:
            raise OSError("backup restore failure")
        return original_replace(source, destination)

    with patch.object(migration.os, "replace", side_effect=fail_promotion_and_restore):
        with pytest.raises(CacheError, match="Recovery files are preserved at"):
            migration.migrate_outputs(legacy.root, apply=True)
    backups = list(legacy.root.glob(".pipeline-migrate-*/backups/*/completion.json"))
    assert len(backups) == 1
    assert backups[0].read_text() == "only original fit package"
    assert legacy.directory.is_dir()
    with pytest.raises(CacheError, match="Unfinished migration workspace"):
        migration.migrate_outputs(legacy.root, apply=True)


def test_cli_defaults_to_dry_run(legacy, capsys):
    legacy.result("process", {"scores.tsv": "score\n"})
    assert migration.main(["--outdir", str(legacy.root)]) == 0
    assert json.loads(capsys.readouterr().out)["status"] == "dry-run"
    assert not (legacy.root / migration.STATE).exists()
