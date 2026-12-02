"""Existing packaged results can be adopted without model execution."""

from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from data_sources.mavedb.analysis._gmm_pipeline import (
    collect_batches,
    file_identity,
    write_json,
)
from data_sources.mavedb.scripts._pipeline_adopt import adopt_processing, unpack_gmm
from data_sources.mavedb.scripts.package_gmm_outputs import (
    NATIVE_TABLE_FILENAMES,
    package_outputs,
)


class GmmAdoptionTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.plan = self.root / "batch_plan.json"
        write_json(
            self.plan,
            {
                "schema_version": 1,
                "status": "batch_plan",
                "configuration": {"profile": "production", "model": "modes"},
                "implementation": {"old_code": "deliberately not current code"},
                "batch_count": 2,
                "assignments": [[1, "study-a", 1], [2, "study-b", 1]],
            },
        )
        batches = []
        for index, study in [(1, "study-a"), (2, "study-b")]:
            batch = self.root / f"batch-{index}"
            outputs = {}
            for name, filename in NATIVE_TABLE_FILENAMES.items():
                native = f"{Path(filename).stem}{index}.tsv"
                relative = f"maves/modes/{native}"
                path = batch / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(f"dataset_id\tscore_urn\tvalue\n{study}\t{study}\t1\n")
                outputs[name] = {"path": relative, **file_identity(path)}
            for name in (
                "study_diagnostics",
                "run_metadata",
                "eligibility",
                "exclusions",
            ):
                extension = "json" if name == "run_metadata" else "tsv"
                relative = f"maves/modes/qc/batch{index}/{name}.{extension}"
                path = batch / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("{}\n" if extension == "json" else "value\n1\n")
                outputs[name] = {"path": relative, **file_identity(path)}
            write_json(
                batch / "summary.json",
                {
                    "schema_version": 1,
                    "status": "completed",
                    "plan": file_identity(self.plan),
                    "batch_index": index,
                    "study_ids": [study],
                    "processed_study_count": 1,
                    "successful_study_count": 1,
                    "failed_study_count": 0,
                    "score_rows_written": 1,
                    "failures": [],
                    "outputs": outputs,
                },
            )
            batches.append(batch)
        collected = self.root / "collected"
        collect_batches(self.plan, batches, collected)
        self.packaged = self.root / "packaged"
        package_outputs(collected, self.packaged)
        self.output = self.root / "adopted"

    def test_adopts_and_repackages_without_current_implementation(self) -> None:
        with patch(
            "data_sources.mavedb.analysis._gmm_pipeline.implementation_identity",
            side_effect=AssertionError("must not inspect current implementation"),
        ):
            plan = unpack_gmm(self.packaged, self.output)
        self.assertEqual(plan["batch_count"], 2)
        self.assertEqual(
            (self.output / "maves/modes/score1.tsv").read_bytes(),
            (self.packaged / "maves/modes/batches/batch1/score.tsv").read_bytes(),
        )
        repackaged = self.root / "repackaged"
        package_outputs(self.output, repackaged)
        self.assertEqual(
            (repackaged / "completion.json").read_bytes(),
            (self.packaged / "completion.json").read_bytes(),
        )

    def test_modified_batch_is_rejected_without_output(self) -> None:
        (self.packaged / "maves/modes/batches/batch1/score.tsv").write_text("bad")
        with self.assertRaisesRegex(ValueError, "identity mismatch"):
            unpack_gmm(self.packaged, self.output)
        self.assertFalse(self.output.exists())

    def test_missing_receipt_is_rejected(self) -> None:
        (self.packaged / "batches/batch2.json").unlink()
        with self.assertRaisesRegex(ValueError, "batch receipts"):
            unpack_gmm(self.packaged, self.output)

    def test_missing_merged_table_is_rejected(self) -> None:
        completion = self.packaged / "completion.json"
        record = json.loads(completion.read_text())
        del record["merged_outputs"]["maves/modes/merged/score.tsv"]
        write_json(completion, record)
        with self.assertRaisesRegex(ValueError, "merged outputs"):
            unpack_gmm(self.packaged, self.output)

    def test_self_consistent_but_incorrect_merged_data_is_rejected(self) -> None:
        merged = self.packaged / "maves/modes/merged/score.tsv"
        merged.write_text(merged.read_text().replace("\t1\n", "\t9\n"))
        completion = self.packaged / "completion.json"
        record = json.loads(completion.read_text())
        record["merged_outputs"]["maves/modes/merged/score.tsv"].update(
            file_identity(merged)
        )
        write_json(completion, record)
        with self.assertRaisesRegex(ValueError, "differs from GMM batches"):
            unpack_gmm(self.packaged, self.output)

    def test_edited_study_coverage_is_rejected(self) -> None:
        receipt = self.packaged / "batches/batch1.json"
        record = json.loads(receipt.read_text())
        record["study_ids"] = ["unplanned-study"]
        write_json(receipt, record)
        with self.assertRaisesRegex(ValueError, "assigned studies"):
            unpack_gmm(self.packaged, self.output)

    def test_edited_completion_is_rejected(self) -> None:
        completion = self.packaged / "completion.json"
        record = json.loads(completion.read_text())
        record["successful_study_count"] = 99
        write_json(completion, record)
        with self.assertRaisesRegex(ValueError, "differs from verified batch"):
            unpack_gmm(self.packaged, self.output)

    def test_escaped_published_path_is_rejected(self) -> None:
        receipt = self.packaged / "batches/batch1.json"
        record = json.loads(receipt.read_text())
        record["outputs"]["scores"]["published_path"] = "../secret.tsv"
        write_json(receipt, record)
        with self.assertRaisesRegex(ValueError, "published GMM output path"):
            unpack_gmm(self.packaged, self.output)


class ProcessingAdoptionTests(unittest.TestCase):
    def test_checks_original_manifest_without_reprocessing(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            files = ["scores.tsv", "metadata.tsv", "dataset_processing.tsv"]
            for name in files:
                (root / name).write_text("fixture\n")
            manifest = {
                "schema_version": 1,
                "counts": {"score_rows": 3},
                "outputs": {
                    name: {"path": name, **file_identity(root / name)} for name in files
                },
            }
            write_json(root / "processing_manifest.json", manifest)
            with patch(
                "data_sources.mavedb.scripts.process_mavedb.validate_tables",
                return_value={"score_rows": 3},
            ) as validate:
                self.assertEqual(adopt_processing(root), manifest)
                validate.assert_called_once_with(root)
            (root / "scores.tsv").write_text("damaged\n")
            with self.assertRaisesRegex(ValueError, "identity mismatch"):
                adopt_processing(root)


if __name__ == "__main__":
    unittest.main()
