"""Archive contract tests, using tiny synthetic dumps and no network calls."""

from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
import stat
import tempfile
import unittest
import zipfile

SCRIPT = Path(__file__).resolve().parents[2] / "scripts/ingest_mavedb_archive.py"
SPEC = importlib.util.spec_from_file_location("ingest_mavedb_archive", SCRIPT)
INGEST = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(INGEST)


class IngestArchiveTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.archive = self.root / "dump.zip"
        self.output = self.root / "published"

    def write_archive(
        self,
        prefix: str = "",
        wrapped_metadata: bool = False,
        score_header: str = "accession,score,hgvs_pro",
    ) -> None:
        metadata = [{"experiments": [{"scoreSets": [{"urn": "urn:mavedb:test-a-1"}]}]}]
        if wrapped_metadata:
            metadata = {"experimentSets": metadata}
        with zipfile.ZipFile(self.archive, "w") as archive:
            archive.writestr(f"{prefix}main.json", json.dumps(metadata))
            archive.writestr(
                f"{prefix}csv/urn:mavedb:test-a-1.scores.csv",
                f"{score_header}\ntest#1,1.5,p.Ala1Val\n",
            )
            archive.writestr(
                f"{prefix}csv/urn:mavedb:test-a-1.counts.csv", "accession,count\n"
            )

    def test_flat_and_nested_dump_layouts_preserve_source_bytes(self) -> None:
        for index, prefix in enumerate(("", "mavedb_dump/", "release/dump/")):
            with self.subTest(prefix=prefix):
                self.write_archive(prefix, wrapped_metadata=bool(index))
                digest = hashlib.sha256(self.archive.read_bytes()).hexdigest()
                bundle = INGEST.ingest_archive(
                    self.archive,
                    self.output / str(index),
                    "fixture://dump",
                    digest.upper(),
                )
                self.assertEqual(bundle.name, f"sha256-{digest}")
                manifest = json.loads((bundle / "manifest.json").read_text())
                self.assertEqual(manifest["archive_sha256"], digest)
                self.assertEqual(manifest["counts"]["metadata_score_sets"], 1)
                self.assertEqual(manifest["counts"]["count_files"], 1)
                with zipfile.ZipFile(self.archive) as archive:
                    for member in archive.namelist():
                        relative = member.removeprefix(prefix)
                        self.assertEqual(
                            (bundle / "mavedb_dump" / relative).read_bytes(),
                            archive.read(member),
                        )

    def test_checksum_mismatch_does_not_publish(self) -> None:
        self.write_archive()
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
            INGEST.ingest_archive(self.archive, self.output, "fixture://dump", "0" * 64)
        self.assertFalse(self.output.exists())

    def test_unsafe_members_do_not_escape_or_publish(self) -> None:
        for name in ("../escaped", "/absolute", "folder/../../escaped"):
            with self.subTest(name=name):
                self.write_archive()
                with zipfile.ZipFile(self.archive, "a") as archive:
                    archive.writestr(name, "unsafe")
                with self.assertRaisesRegex(ValueError, "Unsafe archive member"):
                    INGEST.ingest_archive(self.archive, self.output, "fixture://dump")
                self.assertFalse((self.root / "escaped").exists())
                self.assertEqual(list(self.output.iterdir()), [])

    def test_symbolic_link_is_rejected(self) -> None:
        self.write_archive()
        member = zipfile.ZipInfo("link")
        member.create_system = 3
        member.external_attr = (stat.S_IFLNK | 0o777) << 16
        with zipfile.ZipFile(self.archive, "a") as archive:
            archive.writestr(member, "../escaped")
        with self.assertRaisesRegex(ValueError, "Unsupported archive member type"):
            INGEST.ingest_archive(self.archive, self.output, "fixture://dump")
        self.assertEqual(list(self.output.iterdir()), [])

    def test_invalid_score_header_does_not_publish(self) -> None:
        self.write_archive(score_header="accession,hgvs_pro")
        with self.assertRaisesRegex(ValueError, "no score column"):
            INGEST.ingest_archive(self.archive, self.output, "fixture://dump")
        self.assertEqual(list(self.output.iterdir()), [])

    def test_malformed_metadata_does_not_publish(self) -> None:
        with zipfile.ZipFile(self.archive, "w") as archive:
            archive.writestr("main.json", '{"experimentSets": "invalid"}')
        with self.assertRaisesRegex(ValueError, "experimentSets list"):
            INGEST.ingest_archive(self.archive, self.output, "fixture://dump")
        self.assertEqual(list(self.output.iterdir()), [])

    def test_corrupt_zip_does_not_publish(self) -> None:
        self.archive.write_bytes(b"not a zip")
        with self.assertRaises(zipfile.BadZipFile):
            INGEST.ingest_archive(self.archive, self.output, "fixture://dump")
        self.assertEqual(list(self.output.iterdir()), [])

    def test_multiple_dump_roots_are_rejected(self) -> None:
        self.write_archive()
        with zipfile.ZipFile(self.archive, "a") as archive:
            archive.writestr("another/main.json", "[]")
        with self.assertRaisesRegex(ValueError, "exactly one main.json"):
            INGEST.ingest_archive(self.archive, self.output, "fixture://dump")
        self.assertEqual(list(self.output.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
