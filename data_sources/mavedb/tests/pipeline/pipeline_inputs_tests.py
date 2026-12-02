"""Backwards canonical reuse and adoption without acquiring upstream inputs."""

from __future__ import annotations

import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from data_sources.mavedb.scripts import _pipeline_inputs as inputs
from data_sources.mavedb.scripts import process_mavedb as processing
from data_sources.mavedb.scripts._pipeline_cache import (
    CacheError,
    ResultStore,
    file_identity,
)

FIXTURE = Path(__file__).resolve().parents[2] / "pipeline/assets/processing-smoke"


def tree_identity(path: Path) -> dict:
    return {
        item.relative_to(path).as_posix(): file_identity(item)
        for item in sorted(path.rglob("*"))
        if item.is_file()
    }


class ProcessingReuseTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name).resolve()
        self.store = ResultStore(self.root / "output")
        self.archive = self.root / "archive.zip"
        self.archive.write_bytes(b"immutable synthetic archive identity")
        self.taxonomy = self.root / "taxonomy.dmp"
        shutil.copyfile(FIXTURE / "taxcat.dmp", self.taxonomy)
        self.raw = self.root / "raw"
        shutil.copytree(FIXTURE, self.raw / "mavedb_dump")
        (self.raw / "manifest.json").write_text(
            json.dumps(
                {
                    "archive_sha256": file_identity(self.archive)["sha256"],
                    "source": self.archive.as_uri(),
                    "counts": {"score_files": 4},
                }
            )
        )
        self.legacy = self.store.root / "processed"
        processing.process_mavedb(
            self.raw / "mavedb_dump",
            self.legacy,
            taxonomy_path=self.taxonomy,
            taxonomy_source=self.taxonomy.as_uri(),
            ingest_manifest_path=self.raw / "manifest.json",
        )
        self.params = {
            "outdir": str(self.store.root),
            "ingest_only": False,
            "processed_dir": None,
            "archive": str(self.archive),
            "archive_sha256": None,
            "taxonomy": str(self.taxonomy),
            "zenodo_url": "https://example.invalid/other.zip",
            "taxonomy_url": "https://example.invalid/taxonomy.tar.gz",
            "enabled": ["ingest", "taxonomy", "process", "gmm", "merge"],
            "selected": [],
        }

    def save_native(self) -> Path:
        return self.store.commit(
            "process",
            self.legacy,
            {},
            {
                "raw": tree_identity(self.raw / "mavedb_dump"),
                "taxonomy": file_identity(self.taxonomy),
            },
        )

    def test_legacy_processed_outputs_adopt_without_network_or_computation(
        self,
    ) -> None:
        with patch("subprocess.run", side_effect=AssertionError("must not compute")):
            result = inputs.reusable_processing(self.params, self.store)
        self.assertEqual(result, str(self.legacy))
        self.assertFalse(Path(result).is_symlink())
        self.assertTrue((Path(result) / "pipeline_manifest.json").is_file())
        record = self.store.record("process")
        self.assertEqual(record["settings"], {"adopted": True})
        self.assertEqual(
            record["inputs"]["archive"], file_identity(self.archive)["sha256"]
        )
        self.assertEqual(self.store.get("process"), Path(result))
        self.assertEqual(inputs.reusable_processing(self.params, self.store), result)

    def test_native_completed_processing_reuses_without_upstream_records(self) -> None:
        saved = self.save_native()
        shutil.rmtree(self.raw)
        self.assertEqual(saved, self.legacy)
        self.archive.unlink()
        self.taxonomy.unlink()
        self.assertEqual(
            inputs.reusable_processing(self.params, self.store), str(saved)
        )

    def test_unavailable_original_local_sources_match_their_recorded_file_uris(
        self,
    ) -> None:
        self.archive.unlink()
        self.taxonomy.unlink()
        result = inputs.reusable_processing(self.params, self.store)
        self.assertIsNotNone(result)

    def test_changed_archive_or_taxonomy_content_requires_explicit_rerun(self) -> None:
        self.save_native()
        original_archive = self.archive.read_bytes()
        self.archive.write_bytes(b"changed same path")
        with self.assertRaisesRegex(CacheError, "--rerun ingest,process"):
            inputs.reusable_processing(self.params, self.store)
        self.archive.write_bytes(original_archive)
        self.taxonomy.write_text("changed taxonomy")
        with self.assertRaisesRegex(CacheError, "--rerun references,process"):
            inputs.reusable_processing(self.params, self.store)

    def test_moved_identical_source_files_match_by_content(self) -> None:
        self.save_native()
        moved_archive = self.root / "copied.zip"
        moved_taxonomy = self.root / "copied.dmp"
        shutil.copyfile(self.archive, moved_archive)
        shutil.copyfile(self.taxonomy, moved_taxonomy)
        self.params.update(archive=str(moved_archive), taxonomy=str(moved_taxonomy))
        self.assertIsNotNone(inputs.reusable_processing(self.params, self.store))

    def test_changed_pinned_source_url_is_rejected_without_fetching(self) -> None:
        manifest_path = self.legacy / "processing_manifest.json"
        manifest = json.loads(manifest_path.read_text())
        manifest["ingest"]["source"] = "https://example.invalid/pinned.zip"
        manifest["taxonomy"]["source"] = self.params["taxonomy_url"]
        manifest_path.write_text(json.dumps(manifest))
        self.params["archive"] = None
        self.params["taxonomy"] = None
        self.params["zenodo_url"] = "https://example.invalid/pinned.zip"
        saved = inputs.reusable_processing(self.params, self.store)
        self.assertIsNotNone(saved)
        self.params["zenodo_url"] = "https://example.invalid/new.zip"
        with self.assertRaisesRegex(CacheError, "archive source differs"):
            inputs.reusable_processing(self.params, self.store)

    def test_requested_checksum_must_match_saved_archive(self) -> None:
        self.params["archive_sha256"] = "0" * 64
        with self.assertRaisesRegex(CacheError, "checksum differs"):
            inputs.reusable_processing(self.params, self.store)
        self.params["archive_sha256"] = file_identity(self.archive)["sha256"]
        self.assertIsNotNone(inputs.reusable_processing(self.params, self.store))

    def test_explicit_source_regeneration_and_raw_consumers_skip_shortcut(self) -> None:
        for override in (
            {"ingest_only": True},
            {"processed_dir": "/external"},
            {"enabled": ["tables"]},
            {"selected": ["ingest"]},
            {"selected": ["references"]},
            {"selected": ["process"]},
        ):
            with self.subTest(override=override):
                with patch.object(
                    inputs, "adopt_processing", side_effect=AssertionError("skip")
                ):
                    self.assertIsNone(
                        inputs.reusable_processing(self.params | override, self.store)
                    )
        self.assertIsNone(self.store.record("process"))

    def test_external_saved_processing_does_not_switch_input_modes(self) -> None:
        self.store.commit("process", self.legacy, {"external": True}, {})
        self.assertIsNone(inputs.reusable_processing(self.params, self.store))

    def test_damaged_legacy_and_saved_results_never_trigger_reprocessing(self) -> None:
        (self.legacy / "scores.tsv").write_text("damaged")
        with self.assertRaisesRegex(CacheError, "Cannot adopt saved processing"):
            inputs.reusable_processing(self.params, self.store)

    def test_changed_registered_raw_generation_invalidates_native_processing(
        self,
    ) -> None:
        self.save_native()
        self.store.commit("ingest", self.raw, {}, {})
        self.assertIsNotNone(inputs.reusable_processing(self.params, self.store))
        (self.raw / "mavedb_dump/main.json").write_text("new raw data")
        self.store.commit("ingest", self.raw, {}, {})
        with self.assertRaisesRegex(CacheError, "Saved source data changed"):
            inputs.reusable_processing(self.params, self.store)

    def test_changed_registered_archive_invalidates_legacy_processing(self) -> None:
        source_manifest = json.loads((self.raw / "manifest.json").read_text())
        source_manifest["archive_sha256"] = "f" * 64
        (self.raw / "manifest.json").write_text(json.dumps(source_manifest))
        self.store.commit("ingest", self.raw, {}, {})
        with self.assertRaisesRegex(CacheError, "Saved source archive changed"):
            inputs.reusable_processing(self.params, self.store)

    def test_adopted_remote_source_replacement_at_same_url_is_rejected(self) -> None:
        url = "https://example.invalid/pinned.zip"
        self.params["archive"] = None
        self.params["zenodo_url"] = url
        manifest_path = self.legacy / "processing_manifest.json"
        manifest = json.loads(manifest_path.read_text())
        manifest["ingest"]["source"] = url
        manifest_path.write_text(json.dumps(manifest))
        adopted = Path(inputs.reusable_processing(self.params, self.store))
        record = self.store.record("process")
        provenance = inputs.validate_adopted_processing(self.params, adopted, manifest)
        inputs.validate_registered_sources(self.store, record, provenance)
        # The source URL is intentionally unchanged: only the newly acquired
        # archive's content identity differs from the adopted processing inputs.
        receipt = json.loads((self.raw / "manifest.json").read_text())
        receipt.update(source=url, archive_sha256="f" * 64)
        (self.raw / "manifest.json").write_text(json.dumps(receipt))
        self.store.commit("ingest", self.raw, {"source": url}, {})
        with self.assertRaisesRegex(CacheError, "Saved source archive changed"):
            inputs.validate_registered_sources(self.store, record, provenance)
        with self.assertRaisesRegex(CacheError, "Saved source archive changed"):
            inputs.reusable_processing(self.params, self.store)

    def test_changed_registered_taxonomy_invalidates_processing(self) -> None:
        self.save_native()
        taxonomy_source = self.root / "taxonomy-result"
        taxonomy_source.mkdir()
        (taxonomy_source / "taxcat.dmp").write_text("new taxonomy")
        self.store.commit("taxonomy", taxonomy_source, {}, {})
        with self.assertRaisesRegex(CacheError, "Saved taxonomy changed"):
            inputs.reusable_processing(self.params, self.store)


if __name__ == "__main__":
    unittest.main()
