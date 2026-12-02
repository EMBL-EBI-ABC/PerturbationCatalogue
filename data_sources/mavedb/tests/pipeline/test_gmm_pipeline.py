"""Plan, integrity and completion contracts without running a sampler."""

from __future__ import annotations

from contextlib import redirect_stdout
import csv
from dataclasses import replace
import io
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

from data_sources.mavedb.analysis import _gmm_pipeline as pipeline
from data_sources.mavedb.analysis._gmm_batch import (
    BatchConfig,
    OUTPUT_FILENAMES,
    run_batch,
)
from data_sources.mavedb.scripts import fit_gmm_batch as cli

FIXTURE = Path(__file__).resolve().parents[2] / "pipeline/assets/gmm-smoke"


class GmmPipelineTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        for name in ("scores.tsv", "metadata.tsv"):
            with (FIXTURE / name).open(newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                columns, rows = reader.fieldnames, list(reader)
            copies = [
                dict(row, dataset_id="urn:mavedb:synthetic-gmm-a-1") for row in rows
            ]
            with (self.root / name).open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
                writer.writeheader()
                writer.writerows(rows + copies)
        self.config = BatchConfig(
            scores_path=self.root / "scores.tsv",
            meta_path=self.root / "metadata.tsv",
            out=self.root / "fit",
            model="flexible",
            variants_per_batch=500,
            list_batches=True,
        )
        self.summary = run_batch(self.config)
        self.plan = self.root / "plan.json"
        pipeline.write_json(self.plan, pipeline.make_plan(self.config, self.summary))

    def batch(self, index: int) -> Path:
        folder = self.root / f"batch-{index}"
        files = {
            name: f"maves/flexible/{template.format(index=index)}"
            for name, template in OUTPUT_FILENAMES.items()
        }
        for name in ("study_diagnostics", "run_metadata", "eligibility", "exclusions"):
            files[name] = f"maves/flexible/qc/batch{index}/{name}.tsv"
        outputs = {}
        for name, relative in files.items():
            path = folder / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"fixture output for batch {index}\n")
            outputs[name] = {"path": relative, **pipeline.file_identity(path)}
        studies = [row[1] for row in self.summary.assignments if row[0] == index]
        pipeline.write_json(
            folder / "summary.json",
            {
                "schema_version": 1,
                "status": "completed",
                "plan": pipeline.file_identity(self.plan),
                "batch_index": index,
                "study_ids": studies,
                "processed_study_count": len(studies),
                "successful_study_count": len(studies),
                "failed_study_count": 0,
                "score_rows_written": 500,
                "outputs": outputs,
            },
        )
        return folder

    def test_plan_is_portable_and_batches_are_deterministic(self) -> None:
        self.assertEqual(self.summary.batch_count, 2)
        moved = self.root / "moved"
        moved.mkdir()
        for name in ("scores.tsv", "metadata.tsv"):
            shutil.copyfile(self.root / name, moved / name)
        config = replace(
            self.config,
            scores_path=moved / "scores.tsv",
            meta_path=moved / "metadata.tsv",
            index=1,
            list_batches=False,
        )
        self.assertEqual(pipeline.verify_plan(config, self.plan)["batch_count"], 2)

    def test_changed_input_is_rejected_before_fitting(self) -> None:
        with self.config.scores_path.open("a") as handle:
            handle.write("\n")
        with self.assertRaisesRegex(ValueError, "scores input differs"):
            pipeline.verify_plan(replace(self.config, index=1), self.plan)

    def test_changed_settings_are_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "settings differ"):
            pipeline.verify_plan(
                replace(
                    self.config,
                    index=1,
                    settings=replace(self.config.settings, seed=124),
                ),
                self.plan,
            )

    def test_negative_batch_count_is_rejected(self) -> None:
        plan = json.loads(self.plan.read_text())
        plan["batch_count"] = -1
        pipeline.write_json(self.plan, plan)
        with self.assertRaisesRegex(ValueError, "batch count"):
            pipeline.read_plan(self.plan)

    def test_complete_collection_preserves_native_paths(self) -> None:
        output = self.root / "collected"
        pipeline.collect_batches(self.plan, [self.batch(2), self.batch(1)], output)
        completion = json.loads((output / "completion.json").read_text())
        self.assertEqual(completion["successful_study_count"], 2)
        self.assertEqual(completion["batch_count"], 2)
        self.assertTrue((output / "maves/flexible/score2.tsv").is_file())

    def test_missing_or_duplicate_batches_do_not_publish(self) -> None:
        batch = self.batch(1)
        for batches in ([batch], [batch, batch]):
            with self.subTest(count=len(batches)):
                output = self.root / "collected"
                with self.assertRaises(ValueError):
                    pipeline.collect_batches(self.plan, batches, output)
                self.assertFalse(output.exists())

    def test_modified_outputs_do_not_publish(self) -> None:
        batch = self.batch(1)
        (batch / "maves/flexible/score1.tsv").write_text("corrupt")
        with self.assertRaisesRegex(ValueError, "identity mismatch"):
            pipeline.collect_batches(
                self.plan, [batch, self.batch(2)], self.root / "collected"
            )
        self.assertFalse((self.root / "collected").exists())

    def test_study_failures_are_collected_by_default_and_rejected_when_strict(
        self,
    ) -> None:
        batch1 = self.batch(1)
        record = json.loads((batch1 / "summary.json").read_text())
        record["status"] = "study_failures"
        record["successful_study_count"] = 0
        record["failed_study_count"] = 1
        record["failures"] = [
            {
                "study_id": record["study_ids"][0],
                "reason": "StudyFitError: sampled scores have zero or nonfinite scaled MAD",
            }
        ]
        pipeline.write_json(batch1 / "summary.json", record)
        batch2 = self.batch(2)

        strict_output = self.root / "collected-strict"
        with self.assertRaisesRegex(ValueError, "did not successfully fit"):
            pipeline.collect_batches(
                self.plan, [batch1, batch2], strict_output, fail_on_study_error=True
            )
        self.assertFalse(strict_output.exists())

        output = self.root / "collected-default"
        pipeline.collect_batches(self.plan, [batch1, batch2], output)
        completion = json.loads((output / "completion.json").read_text())
        self.assertEqual(completion["status"], "study_failures")
        self.assertEqual(completion["processed_study_count"], 2)
        self.assertEqual(completion["successful_study_count"], 1)
        self.assertEqual(completion["failed_study_count"], 1)
        self.assertEqual(len(completion["failures"]), 1)

    def test_study_failures_return_nonzero_and_keep_a_result_record(self) -> None:
        selected = tuple(row[1] for row in self.summary.assignments if row[0] == 1)
        summary = replace(
            self.summary,
            batch_index=1,
            selected_study_ids=selected,
            processed_study_count=1,
            failed_study_count=1,
            list_batches=False,
        )
        result = self.root / "failure.json"
        with patch(
            "data_sources.mavedb.analysis._gmm_batch.run_batch", return_value=summary
        ):
            with redirect_stdout(io.StringIO()):
                status = cli.main(
                    [
                        "--scores",
                        str(self.config.scores_path),
                        "--meta",
                        str(self.config.meta_path),
                        "--model",
                        "flexible",
                        "--variants_per_batch",
                        "500",
                        "--index",
                        "1",
                        "--expected-plan",
                        str(self.plan),
                        "--summary-json",
                        str(result),
                        "--fail-on-study-error",
                    ]
                )
        self.assertEqual(status, 3)
        self.assertEqual(json.loads(result.read_text())["status"], "study_failures")


if __name__ == "__main__":
    unittest.main()
