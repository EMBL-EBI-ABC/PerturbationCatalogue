"""Exercise real canonical processing and workflow publication on tiny inputs."""

from __future__ import annotations

import csv
import io
import json
from pathlib import Path
import shutil
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))

import download_taxonomy as taxonomy_download
import process_mavedb as processing

FIXTURE = Path(__file__).resolve().parents[2] / "pipeline/assets/processing-smoke"


class ProcessingWorkflowTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.bundle = self.root / "raw"
        shutil.copytree(FIXTURE, self.bundle / "mavedb_dump")
        (self.bundle / "manifest.json").write_text(
            json.dumps(
                {
                    "archive_sha256": "1" * 64,
                    "source": "fixture://processing-smoke",
                    "counts": {"score_files": 4},
                }
            )
        )
        self.taxonomy = FIXTURE / "taxcat.dmp"
        self.output = self.root / "processed"

    def process(self) -> dict[str, int]:
        with patch.object(
            processing,
            "download_taxonomy",
            side_effect=AssertionError("Processing must not access the network"),
        ):
            processing.process_mavedb(
                self.bundle / "mavedb_dump",
                self.output,
                taxonomy_path=self.taxonomy,
                taxonomy_source="fixture://taxonomy",
                ingest_manifest_path=self.bundle / "manifest.json",
                compatibility_tables=False,
            )
        return json.loads((self.output / "processing_manifest.json").read_text())[
            "counts"
        ]

    def rewrite_table(self, name: str, change) -> None:
        path = self.output / name
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns = reader.fieldnames
            rows = list(reader)
        change(rows)
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

    def test_real_processing_retains_rows_and_records_exclusions(self) -> None:
        counts = self.process()
        self.assertEqual(counts["included_datasets"], 1)
        self.assertEqual(counts["excluded_datasets"], 3)
        self.assertEqual(counts["score_rows"], 4)
        for reason in (
            "explicitly_excluded",
            "missing_targets",
            "no_eligible_analysis_rows",
        ):
            self.assertEqual(counts[f"excluded_{reason}"], 1)
        with (self.output / "scores.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([row["source_row"] for row in rows], ["1", "2", "3", "4"])
        self.assertEqual(rows[0]["hgvs_pro"], rows[1]["hgvs_pro"])
        self.assertEqual(rows[2]["score"], "NA")
        self.assertEqual(rows[3]["score_raw"], "invalid")
        manifest = json.loads((self.output / "processing_manifest.json").read_text())
        self.assertEqual(manifest["counts"], counts)
        self.assertEqual(
            manifest["taxonomy"]["sha256"],
            processing.file_identity(self.taxonomy)["sha256"],
        )
        for name, identity in manifest["outputs"].items():
            self.assertEqual(
                identity["sha256"],
                processing.file_identity(self.output / name)["sha256"],
            )

    def test_duplicate_score_identity_is_rejected(self) -> None:
        self.process()
        self.rewrite_table("scores.tsv", lambda rows: rows[1].update(source_row="1"))
        with self.assertRaisesRegex(ValueError, "source_row"):
            processing.validate_tables(self.output)

    def test_score_metadata_count_mismatch_is_rejected(self) -> None:
        self.process()
        self.rewrite_table("metadata.tsv", lambda rows: rows[0].update(n_variants="5"))
        with self.assertRaisesRegex(ValueError, "row counts"):
            processing.validate_tables(self.output)

    def test_missing_explicit_taxonomy_does_not_publish(self) -> None:
        with self.assertRaisesRegex(FileNotFoundError, "(?i)taxonomy"):
            processing.process_mavedb(
                self.bundle / "mavedb_dump",
                self.output,
                taxonomy_path=self.root / "missing",
                ingest_manifest_path=self.bundle / "manifest.json",
            )
        self.assertFalse(self.output.exists())

    def test_failed_output_check_does_not_publish(self) -> None:
        with patch.object(
            processing, "validate_tables", side_effect=ValueError("invalid")
        ):
            with self.assertRaisesRegex(ValueError, "invalid"):
                self.process()
        self.assertFalse(self.output.exists())

    def test_failed_output_check_preserves_previous_publication(self) -> None:
        self.process()
        previous = {path.name: path.read_bytes() for path in self.output.iterdir()}
        with patch.object(
            processing, "validate_tables", side_effect=ValueError("invalid")
        ):
            with self.assertRaisesRegex(ValueError, "invalid"):
                self.process()
        self.assertEqual(
            {path.name: path.read_bytes() for path in self.output.iterdir()}, previous
        )

    def test_manifest_mode_requires_explicit_taxonomy(self) -> None:
        with patch.object(processing, "download_taxonomy") as download:
            with self.assertRaisesRegex(ValueError, "explicit --taxonomy"):
                processing.process_mavedb(
                    self.bundle / "mavedb_dump",
                    self.output,
                    ingest_manifest_path=self.bundle / "manifest.json",
                )
        download.assert_not_called()
        self.assertFalse(self.output.exists())

    def test_standalone_run_removes_stale_optional_reports(self) -> None:
        self.process()
        processing.process_mavedb(
            self.bundle / "mavedb_dump", self.output, taxonomy_path=self.taxonomy
        )
        self.assertEqual(
            {path.name for path in self.output.iterdir()},
            {"scores.tsv", "metadata.tsv", "maves"},
        )

    def test_input_manifest_count_mismatch_is_rejected(self) -> None:
        manifest = self.bundle / "manifest.json"
        data = json.loads(manifest.read_text())
        data["counts"]["score_files"] = 5
        manifest.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "score-file count"):
            self.process()
        self.assertFalse(self.output.exists())


class TaxonomyDownloadTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.archive = self.root / "taxcat.tar.gz"
        self.output = self.root / "taxonomy"

    def write_archive(self, names: tuple[str, ...]) -> None:
        content = (FIXTURE / "taxcat.dmp").read_bytes()
        with tarfile.open(self.archive, "w:gz") as archive:
            for name in names:
                member = tarfile.TarInfo(name)
                member.size = len(content)
                archive.addfile(member, io.BytesIO(content))

    def test_snapshot_records_exact_archive_and_taxonomy_bytes(self) -> None:
        self.write_archive(("snapshot/categories.dmp", "../../ignored"))
        taxonomy_download.download_taxonomy(self.output, self.archive.as_uri())
        manifest = json.loads((self.output / "manifest.json").read_text())
        self.assertEqual(manifest["source"], self.archive.as_uri())
        self.assertEqual(
            manifest["sha256"],
            processing.file_identity(FIXTURE / "taxcat.dmp")["sha256"],
        )
        self.assertEqual(manifest["archive"], processing.file_identity(self.archive))

        self.assertEqual(
            {path.name for path in self.output.iterdir()},
            {"manifest.json", "taxcat.dmp"},
        )

    def test_ambiguous_categories_does_not_publish(self) -> None:
        self.write_archive(("one/categories.dmp", "two/categories.dmp"))
        with self.assertRaisesRegex(ValueError, "one categories.dmp"):
            taxonomy_download.download_taxonomy(self.output, self.archive.as_uri())
        self.assertFalse(self.output.exists())

    def test_corrupt_archive_does_not_publish(self) -> None:
        self.archive.write_bytes(b"not a tar archive")
        with self.assertRaisesRegex(ValueError, "Invalid NCBI taxonomy archive"):
            taxonomy_download.download_taxonomy(self.output, self.archive.as_uri())
        self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main()
