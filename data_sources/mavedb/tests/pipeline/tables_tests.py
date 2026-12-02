"""Independent tables preserve the processor's source-score aggregation contract."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import shutil
from unittest.mock import patch

import pytest

from data_sources.mavedb.scripts import generate_tables as tables
from data_sources.mavedb.scripts import process_mavedb as processing

FIXTURE = Path(__file__).resolve().parents[2] / "pipeline/assets/processing-smoke"


@pytest.fixture
def inputs(tmp_path: Path) -> tuple[Path, Path, Path]:
    source = tmp_path / "raw source" / "mavedb_dump"
    shutil.copytree(FIXTURE, source)
    metadata_path = source / "main.json"
    metadata = json.loads(metadata_path.read_text())
    target = metadata[0]["experiments"][0]["scoreSets"][0]["targetGenes"][0]
    target["externalIdentifiers"] = [
        {"identifier": {"dbName": "UniProt", "identifier": "P12345"}, "offset": 5}
    ]
    metadata_path.write_text(json.dumps(metadata))
    score_file = source / "csv/urn-mavedb-synthetic-a-1.scores.csv"
    with score_file.open("a", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["urn:mavedb:synthetic-a-1#5", "", "p.[Ala1Val;Gly2Asp]", 5])
        writer.writerow(["urn:mavedb:synthetic-a-1#6", "", "p.Ala1Ala", 4])
    ingest_manifest = source.parent / "manifest.json"
    ingest_manifest.write_text(
        json.dumps(
            {
                "archive_sha256": "1" * 64,
                "source": "fixture://tables",
                "counts": {"score_files": 4},
            }
        )
    )
    processed = tmp_path / "canonical"
    taxonomy = source / "taxcat.dmp"
    processing.process_mavedb(
        source,
        processed,
        taxonomy_path=taxonomy,
        ingest_manifest_path=ingest_manifest,
        compatibility_tables=False,
    )
    return source, processed, taxonomy


def snapshot(root: Path) -> dict[str, bytes]:
    return {
        path.relative_to(root).as_posix(): path.read_bytes()
        for path in root.rglob("*")
        if path.is_file()
    }


def test_tables_match_standalone_defaults_and_preserve_inputs(inputs, tmp_path):
    source, processed, taxonomy = inputs
    previous = snapshot(source), snapshot(processed)
    integrated = tmp_path / "integrated"
    processing.process_mavedb(
        source,
        integrated,
        taxonomy_path=taxonomy,
        ingest_manifest_path=source.parent / "manifest.json",
    )
    manifest = json.loads((integrated / "processing_manifest.json").read_text())
    assert manifest["settings"]["tables"] is True
    output = tmp_path / "independent tables"
    completion = tables.generate_tables(source, processed, taxonomy, output)
    for name in tables.TABLE_COLUMNS:
        relative = f"maves/{name}.tsv"
        assert (output / relative).read_bytes() == (integrated / relative).read_bytes()
        identity = completion["outputs"][relative]
        assert (
            processing.file_identity(output / relative)["sha256"] == identity["sha256"]
        )
    assert completion["outputs"]["maves/doubles.tsv"]["rows"] > 0
    assert completion["dataset_ids"] == ["urn:mavedb:synthetic-a-1"]
    with (output / "maves/singles.tsv").open() as handle:
        singles = list(csv.DictReader(handle, delimiter="\t"))
    assert {row["position"] for row in singles} == {"6"}
    assert previous == (snapshot(source), snapshot(processed))


@pytest.mark.parametrize("changed", ["raw", "metadata", "taxonomy", "canonical"])
def test_mismatched_inputs_are_not_published(inputs, tmp_path, changed):
    source, processed, taxonomy = inputs
    path = {
        "raw": source / "csv/urn-mavedb-synthetic-a-1.scores.csv",
        "metadata": source / "main.json",
        "taxonomy": taxonomy,
        "canonical": processed / "scores.tsv",
    }[changed]
    if changed == "raw":
        path.write_text(path.read_text().replace(";Gly2Asp", ";Gly2Val"))
    else:
        with path.open("a") as handle:
            handle.write("\n")
    output = tmp_path / "tables"
    with pytest.raises(ValueError, match="differ"):
        tables.generate_tables(source, processed, taxonomy, output)
    assert not output.exists()


def test_missing_provenance_does_not_guess_source_identity(inputs, tmp_path):
    source, processed, taxonomy = inputs
    (processed / "processing_manifest.json").unlink()
    with pytest.raises(ValueError, match="processing_manifest"):
        tables.generate_tables(source, processed, taxonomy, tmp_path / "tables")


def test_cli_and_existing_output_protection(inputs, tmp_path):
    source, processed, taxonomy = inputs
    output = tmp_path / "tables"
    assert (
        tables.main(
            [
                "--input",
                str(source),
                "--processed",
                str(processed),
                "--taxonomy",
                str(taxonomy),
                "--output",
                str(output),
            ]
        )
        == 0
    )
    previous = snapshot(output)
    with pytest.raises(FileExistsError):
        tables.generate_tables(source, processed, taxonomy, output)
    assert snapshot(output) == previous


def test_failure_leaves_no_partial_publication(inputs, tmp_path):
    source, processed, taxonomy = inputs
    output = tmp_path / "tables"
    with patch.object(processing, "dataset_analysis", side_effect=ValueError("broken")):
        with pytest.raises(ValueError, match="broken"):
            tables.generate_tables(source, processed, taxonomy, output)
    assert not output.exists()
