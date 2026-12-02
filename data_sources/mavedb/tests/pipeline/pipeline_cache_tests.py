"""Durable completion, interruption, corruption and writer-lock contracts."""

from __future__ import annotations

import json
import shutil
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

from data_sources.mavedb.scripts import _pipeline_cache as cache


class ResultStoreTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.source = self.root / "task-work"
        self.source.mkdir()
        (self.source / "scores.tsv").write_text("id\tscore\none\t1.0\n")
        (self.source / "qc").mkdir()
        (self.source / "qc" / "counts.json").write_text('{"rows": 1}\n')
        self.store = cache.ResultStore(self.root / "published")
        self.settings = {"model": "modes", "profile": "production"}
        self.inputs = {"scores": {"bytes": 20, "sha256": "1" * 64}}

    def commit(self, stage: str = "gmm") -> Path:
        return self.store.commit(stage, self.source, self.settings, self.inputs)

    def test_missing_result_is_a_miss_and_unregistered_partial_is_ignored(self) -> None:
        self.assertIsNone(self.store.get("gmm"))
        partial = self.store.root / ".gmm-fit-staging-interrupted"
        partial.mkdir(parents=True)
        (partial / "scores.tsv").write_text("unfinished")
        self.assertIsNone(self.store.get("gmm"))

    def test_complete_result_survives_removal_of_task_work(self) -> None:
        result = self.commit()
        shutil.rmtree(self.source)
        self.assertEqual(self.store.get("gmm", self.settings, self.inputs), result)
        self.assertEqual((result / "scores.tsv").read_text(), "id\tscore\none\t1.0\n")
        record = self.store.record("gmm")
        self.assertEqual(record["settings"], self.settings)
        self.assertEqual(record["inputs"], self.inputs)
        self.assertIn("implementation", record)

    def test_content_identical_timestamp_changes_do_not_invalidate(self) -> None:
        result = self.commit()
        (result / "scores.tsv").touch()
        self.assertEqual(self.store.get("gmm"), result)

    def test_saved_result_is_portable_when_whole_output_root_moves(self) -> None:
        result = self.commit()
        relative = result.relative_to(self.store.root)
        moved = self.root / "transferred"
        shutil.move(self.store.root, moved)
        self.assertEqual(
            cache.ResultStore(moved).get("gmm"), moved.resolve() / relative
        )

    def test_symlinked_source_files_are_copied_as_durable_files(self) -> None:
        external = self.root / "scores.dat"
        external.write_text("external data")
        (self.source / "linked.tsv").symlink_to(external)
        result = self.commit()
        external.unlink()
        self.assertFalse((result / "linked.tsv").is_symlink())
        self.assertEqual((result / "linked.tsv").read_text(), "external data")
        self.assertEqual(self.store.get("gmm"), result)

    def test_damaged_registered_outputs_never_become_a_miss(self) -> None:
        for damage in (
            "changed",
            "missing",
            "added",
            "directory",
            "manifest",
            "symlink",
        ):
            with self.subTest(damage=damage):
                stage = "gmm"
                store = cache.ResultStore(self.root / f"published-{damage}")
                result = store.commit(stage, self.source, self.settings, self.inputs)
                if damage == "changed":
                    (result / "scores.tsv").write_text("changed")
                elif damage == "missing":
                    (result / "scores.tsv").unlink()
                elif damage == "added":
                    (result / "unexpected.tsv").write_text("unexpected")
                elif damage == "directory":
                    shutil.rmtree(result)
                elif damage == "manifest":
                    (result / cache.MANIFEST_NAME).write_text("{}")
                else:
                    (result / "unexpected").symlink_to(
                        self.source, target_is_directory=True
                    )
                with self.assertRaisesRegex(cache.CacheError, "--rerun"):
                    store.get(stage)

    def test_changed_settings_and_inputs_require_explicit_rerun(self) -> None:
        self.commit()
        with self.assertRaisesRegex(cache.CacheError, "Settings differ.*--rerun gmm"):
            self.store.get("gmm", {"model": "flexible"})
        with self.assertRaisesRegex(cache.CacheError, "Inputs differ.*--rerun gmm"):
            self.store.get("gmm", inputs={"scores": {"sha256": "different"}})
        self.assertIsNotNone(self.store.get("gmm", self.settings, self.inputs))

    def test_malformed_registered_entry_is_not_treated_as_a_miss(self) -> None:
        self.commit()
        state = json.loads(self.store.state_path.read_text())
        state["results"]["gmm"] = None
        self.store.state_path.write_text(json.dumps(state))
        with self.assertRaisesRegex(cache.CacheError, "Damaged saved gmm"):
            self.store.get("gmm")
        with self.assertRaisesRegex(cache.CacheError, "Damaged saved gmm"):
            self.store.record("gmm")

    def test_rerun_attempt_is_persisted_and_completed_attempt_is_cleared(self) -> None:
        self.assertIsNone(self.store.pending("gmm"))
        first = self.store.begin("gmm")
        self.assertEqual(cache.ResultStore(self.store.root).begin("gmm"), first)
        second = self.store.begin("gmm", rerun=True)
        self.assertNotEqual(first, second)
        result = self.commit()
        self.assertEqual(result, self.store.root / "gmm-fit")
        self.assertEqual(self.store.record("gmm")["generation"], second)
        self.assertIsNone(self.store.pending("gmm"))

    def test_old_completed_result_is_preserved_while_replacement_is_pending(
        self,
    ) -> None:
        result = self.commit()
        original_record = self.store.record("gmm")
        attempt = self.store.begin("gmm", rerun=True)
        self.assertEqual(self.store.get("gmm"), result)
        self.assertEqual(
            self.store.record("gmm")["generation"], original_record["generation"]
        )
        self.assertEqual(self.store.pending("gmm"), attempt)

    def test_failed_copy_preserves_active_result_and_pending_attempt(self) -> None:
        result = self.commit()
        attempt = self.store.begin("gmm", rerun=True)
        with patch.object(cache.shutil, "copytree", side_effect=OSError("disk full")):
            with self.assertRaisesRegex(OSError, "disk full"):
                self.commit()
        self.assertEqual(self.store.get("gmm"), result)
        self.assertEqual(self.store.pending("gmm"), attempt)

    def test_failed_state_promotion_preserves_old_active_result(self) -> None:
        result = self.commit()
        previous_record = self.store.record("gmm")
        previous_bytes = (result / "scores.tsv").read_bytes()
        (self.source / "scores.tsv").write_text("replacement output")
        attempt = self.store.begin("gmm", rerun=True)
        original = cache._write_json

        def fail_state(path: Path, value: dict) -> None:
            if path == self.store.state_path:
                raise OSError("state write failed")
            original(path, value)

        with patch.object(cache, "_write_json", side_effect=fail_state):
            with self.assertRaisesRegex(OSError, "state write failed"):
                self.commit()
        self.assertEqual(self.store.get("gmm"), result)
        self.assertEqual((result / "scores.tsv").read_bytes(), previous_bytes)
        self.assertEqual(self.store.record("gmm"), previous_record)
        self.assertEqual(self.store.pending("gmm"), attempt)
        replacement = self.commit()
        self.assertEqual(replacement, result)
        self.assertEqual(self.store.record("gmm")["generation"], attempt)
        self.assertTrue(result.is_dir())
        self.assertEqual(self.store.get("gmm"), replacement)
        self.assertEqual((replacement / "scores.tsv").read_text(), "replacement output")
        self.assertFalse(any(self.store.root.glob(".*-staging-*")))

    def test_all_public_stages_use_real_fixed_folders(self) -> None:
        for stage, relative in cache.PUBLIC_STAGE_PATHS.items():
            with self.subTest(stage=stage):
                output = self.commit(stage)
                self.assertEqual(output, self.store.root / relative)
                self.assertTrue(output.is_dir())
                self.assertFalse(output.is_symlink())
                self.assertEqual(self.store.get(stage), output)
                self.assertEqual(self.store.record(stage)["result_path"], relative)
                self.assertTrue((output / "pipeline_manifest.json").is_file())
        state = json.loads(self.store.state_path.read_text())
        self.assertEqual(self.store.state_path, self.store.root / "pipeline_state.json")
        self.assertEqual(state["schema_version"], 2)
        self.assertFalse((self.store.root / ".pipeline").exists())

    def test_references_commit_retires_legacy_taxonomy_only_after_success(self) -> None:
        taxonomy_source = self.root / "legacy-taxonomy"
        taxonomy_source.mkdir()
        (taxonomy_source / "taxcat.dmp").write_text("saved taxonomy")
        (taxonomy_source / "manifest.json").write_text('{"sha256":"legacy"}\n')
        self.store.commit("taxonomy", taxonomy_source, {}, {})
        taxonomy_result = self.store.root / "references" / "taxonomy"
        old_taxcat = (taxonomy_result / "taxcat.dmp").read_bytes()
        old_manifest = (taxonomy_result / "pipeline_manifest.json").read_bytes()
        old_record = self.store.record("taxonomy")

        reference_source = self.root / "new-references"
        reference_source.mkdir()
        (reference_source / "manifest.json").write_text('{"schema_version":1}\n')
        (reference_source / "variants.tsv").write_text("ref\nnew\n")
        attempt = self.store.begin("references", rerun=True)
        write_json = cache._write_json

        def fail_state(path: Path, value: dict) -> None:
            if path == self.store.state_path:
                raise OSError("state write failed")
            write_json(path, value)

        with patch.object(cache, "_write_json", side_effect=fail_state):
            with self.assertRaisesRegex(OSError, "state write failed"):
                self.store.commit("references", reference_source, {}, {})
        self.assertEqual((taxonomy_result / "taxcat.dmp").read_bytes(), old_taxcat)
        self.assertEqual(
            (taxonomy_result / "pipeline_manifest.json").read_bytes(), old_manifest
        )
        self.assertEqual(self.store.record("taxonomy"), old_record)
        self.assertEqual(self.store.pending("references"), attempt)

        self.store.commit("references", reference_source, {}, {})
        self.assertIsNone(self.store.record("taxonomy"))
        self.assertIsNotNone(self.store.record("references"))
        self.assertEqual(self.store.get("references"), self.store.root / "references")

    def test_failed_rollback_preserves_previous_output_for_manual_recovery(
        self,
    ) -> None:
        destination = self.commit()
        previous_bytes = (destination / "scores.tsv").read_bytes()
        self.store.begin("gmm", rerun=True)
        old_state = self.store.state_path.read_bytes()
        (self.source / "scores.tsv").write_text("replacement output")
        write_json = cache._write_json
        rename = Path.rename

        def fail_state(path: Path, value: dict) -> None:
            if path == self.store.state_path:
                raise OSError("state write failed")
            write_json(path, value)

        def fail_restore(path: Path, target: Path) -> Path:
            if path.name == "previous" and Path(target) == destination:
                raise OSError("rollback rename denied")
            return rename(path, target)

        with patch.object(cache, "_write_json", side_effect=fail_state), patch.object(
            Path, "rename", fail_restore
        ):
            with self.assertRaisesRegex(
                cache.CacheError, "Recovery files are preserved"
            ) as raised:
                self.commit()
        workspaces = list(self.store.root.glob(".gmm-fit-staging-*"))
        self.assertEqual(len(workspaces), 1)
        recovery = workspaces[0]
        self.assertIn(str(recovery), str(raised.exception))
        self.assertEqual(
            (recovery / "previous/scores.tsv").read_bytes(), previous_bytes
        )
        self.assertEqual(
            (recovery / "pipeline_state.previous.json").read_bytes(), old_state
        )
        self.assertFalse(destination.exists())
        # The reported files are sufficient to restore the original usable cache.
        (recovery / "previous").rename(destination)
        shutil.copyfile(
            recovery / "pipeline_state.previous.json", self.store.state_path
        )
        self.assertEqual(self.store.get("gmm"), destination)
        self.assertEqual((destination / "scores.tsv").read_bytes(), previous_bytes)

    def test_reruns_replace_one_directory_without_retaining_history(self) -> None:
        original = self.commit()
        old_id = self.store.record("gmm")["generation"]
        (self.source / "scores.tsv").write_text("new output")
        replacement = self.commit()
        self.assertEqual(replacement, original)
        self.assertEqual((replacement / "scores.tsv").read_text(), "new output")
        self.assertNotEqual(self.store.record("gmm")["generation"], old_id)
        directories = {path.name for path in self.store.root.iterdir() if path.is_dir()}
        self.assertEqual(directories, {"gmm-fit"})

    def test_new_attempt_plan_and_batch_supersede_old_index_keys(self) -> None:
        for prefix, suffix, expected in (
            ("gmm-plan", "", Path("gmm-plan")),
            ("gmm-batch", "-2", Path("gmm-batches/batch2")),
        ):
            with self.subTest(prefix=prefix):
                previous = f"{prefix}-{'a' * 32}{suffix}"
                current = f"{prefix}-{'b' * 32}{suffix}"
                first = self.commit(previous)
                second = self.commit(current)
                self.assertEqual(first, second)
                self.assertEqual(second, self.store.root / expected)
                self.assertIsNone(self.store.get(previous))
                self.assertEqual(self.store.get(current), second)
                state = json.loads(self.store.state_path.read_text())
                self.assertNotIn(previous, state["results"])

    def test_legacy_layout_requires_migration_but_migration_can_take_lock(self) -> None:
        (self.store.root / ".pipeline").mkdir(parents=True)
        with self.store.lock():
            for operation in (
                lambda: self.store.get("gmm"),
                lambda: self.store.begin("gmm"),
                lambda: self.commit(),
            ):
                with self.subTest(operation=operation):
                    with self.assertRaisesRegex(
                        cache.CacheError, "migrate_pipeline_outputs.py.*--outdir"
                    ):
                        operation()
        self.assertFalse(self.store.state_path.exists())

    def test_linked_output_requires_migration_instead_of_overwriting_target(
        self,
    ) -> None:
        self.store.root.mkdir()
        (self.store.root / "gmm-fit").symlink_to(self.source, target_is_directory=True)
        original = (self.source / "scores.tsv").read_bytes()
        for operation in (lambda: self.store.get("gmm"), lambda: self.commit()):
            with self.assertRaisesRegex(cache.CacheError, "Migrate these outputs"):
                operation()
        self.assertEqual((self.source / "scores.tsv").read_bytes(), original)

    def test_run_lock_refuses_second_writer_but_allows_worker_registration(
        self,
    ) -> None:
        with self.store.lock():
            with self.assertRaisesRegex(cache.CacheError, "Another pipeline"):
                with cache.ResultStore(self.store.root).lock():
                    self.fail("Second writer must not acquire the run lock")
            self.commit()
        with cache.ResultStore(self.store.root).lock():
            self.assertIsNotNone(self.store.get("gmm"))

    def test_parallel_batch_commits_do_not_lose_state_updates(self) -> None:
        stages = [f"gmm-batch-{'a' * 32}-{index}" for index in range(1, 7)]
        with ThreadPoolExecutor(max_workers=3) as executor:
            results = list(executor.map(self.commit, stages))
        for stage, result in zip(stages, results):
            self.assertEqual(self.store.get(stage), result)

    def test_invalid_schema_pending_and_paths_are_rejected(self) -> None:
        with self.assertRaisesRegex(cache.CacheError, "Invalid stage"):
            self.store.begin("../../escape")
        self.store.begin("gmm")
        state = json.loads(self.store.state_path.read_text())
        state["pending"]["gmm"] = "../../escape"
        self.store.state_path.write_text(json.dumps(state))
        with self.assertRaisesRegex(cache.CacheError, "Invalid unfinished"):
            self.store.pending("gmm")
        with self.assertRaisesRegex(cache.CacheError, "Invalid unfinished"):
            self.commit()
        state["schema_version"] = 99
        self.store.state_path.write_text(json.dumps(state))
        with self.assertRaisesRegex(cache.CacheError, "Unsupported or damaged"):
            self.store.get("gmm")


if __name__ == "__main__":
    unittest.main()
