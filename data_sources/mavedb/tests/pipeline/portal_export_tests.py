"""Exercise the portal exporter using small completed-run artifacts."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import pyarrow.parquet as pq
import pytest

from data_sources.mavedb.analysis._gmm_pipeline import collect_batches, write_json
from data_sources.mavedb.scripts import generate_tables
from data_sources.mavedb.scripts import portal_export as export
from data_sources.mavedb.scripts import process_mavedb as processing
from data_sources.mavedb.scripts._pipeline_cache import file_identity
from data_sources.mavedb.scripts.package_gmm_outputs import package_outputs
from data_sources.mavedb.tests.pipeline.nextflow_reuse_tests import (
    FIXTURE,
    OfflinePipeline,
    _fake_batches,
    pytestmark as nextflow_required,
)

FITTED_ID = "urn:mavedb:synthetic-a-1"
FAILED_ID = "urn:mavedb:synthetic-a-2"
EXCLUDED_ID = "urn:mavedb:synthetic-a-3"
UNSELECTED_ID = "urn:mavedb:synthetic-a-4"
META_COLUMNS = (
    "dataset_id",
    "position_reference",
    "offset_uniprot",
    "identifier_uniprot",
    *export.DATASET_COUNTS,
    *export.COVERAGE,
)


def _tsv(path: Path, columns: tuple[str, ...], rows: list[tuple]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)
    return path


def _gmm_artifacts(
    root: Path, diagnostics: list[tuple], fitted: list[tuple], exclusions: list[tuple]
) -> None:
    with TemporaryDirectory(dir=root) as temporary:
        workspace = Path(temporary)
        plan = workspace / "batch_plan.json"
        write_json(
            plan,
            {
                "schema_version": 1,
                "status": "batch_plan",
                "configuration": {
                    "profile": "production",
                    "model": "modes",
                    "input_format": "catalogue",
                },
                "inputs": {
                    key: file_identity(root / f"processed/{key}.tsv")
                    for key in ("scores", "metadata")
                },
                "batch_count": len(diagnostics),
                "assignments": [
                    [index, row[0], row[4]] for index, row in enumerate(diagnostics, 1)
                ],
            },
        )
        batches = _fake_batches(workspace / "fit", plan)
        for batch, diagnostic in zip(batches, diagnostics, strict=True):
            receipt = batch / "summary.json"
            record = json.loads(receipt.read_text())
            study_id, success, *_ = diagnostic
            scores = [row for row in fitted if row[0] == study_id]
            tables = {
                "scores": (
                    ("score_urn", "source_row", "hgvs_pro", "w", "model", "top_model"),
                    scores,
                ),
                "study_diagnostics": (
                    (
                        "study_id",
                        "success",
                        "top_model",
                        *export.FIT_COUNTS,
                        "failure_reason",
                        "candidate_warnings",
                    ),
                    [diagnostic],
                ),
                "eligibility": (("study_id", "reason", "details"), exclusions),
            }
            for name, (columns, rows) in tables.items():
                identity = record["outputs"][name]
                path = _tsv(batch / identity["path"], columns, rows)
                identity.update(file_identity(path))
            failed = success == "FALSE"
            record.update(
                status="study_failures" if failed else "completed",
                successful_study_count=int(not failed),
                failed_study_count=int(failed),
                score_rows_written=len(scores),
            )
            write_json(receipt, record)
        collected = workspace / "collected"
        collect_batches(plan, batches, collected)
        package_outputs(collected, root / "gmm")


@pytest.fixture
def completed_run(tmp_path: Path) -> Path:
    metadata = [
        (
            dataset,
            "uniprot",
            "10",
            "P12345",
            *(
                5 if field == "region_length" else "NA"
                for field in export.DATASET_COUNTS
            ),
            *(0.5 for _ in export.COVERAGE),
        )
        for dataset in (FITTED_ID, FAILED_ID, EXCLUDED_ID, UNSELECTED_ID)
    ]
    _tsv(tmp_path / "processed/metadata.tsv", META_COLUMNS, metadata)
    _tsv(tmp_path / "processed/scores.tsv", ("dataset_id", "score"), [(FITTED_ID, 2.0)])
    processing = tmp_path / "processed/processing_manifest.json"
    write_json(
        processing,
        {
            "schema_version": 1,
            "outputs": {
                filename: file_identity(processing.parent / filename)
                for filename in ("metadata.tsv", "scores.tsv")
            },
        },
    )
    singles = _tsv(
        tmp_path / "tables/maves/singles.tsv",
        (
            "score_urn",
            "target_name",
            "identifier_uniprot",
            "taxid",
            "position",
            "wt",
            "mut",
            "score",
            "n",
            "sd",
        ),
        [
            (FITTED_ID, "Protein A", "P12345", 9606, 11, "A", "V", 2.0, 2, 0.4),
            (FITTED_ID, "Protein A", "P12345", 9606, 12, "A", "stop", 0.2, 1, "NA"),
            (FAILED_ID, "Protein A", "P12345", 9606, 11, "A", "V", 0.1, 1, "NA"),
            (EXCLUDED_ID, "Protein A", "P12345", 9606, 11, "A", "V", 4.0, 1, "NA"),
            (EXCLUDED_ID, "Protein A", "P12345", 9606, 11, "A", "V", 4.0, 1, "NA"),
            (EXCLUDED_ID, "Protein B", "Q12345", 9606, 11, "A", "V", 5.0, 1, "NA"),
        ],
    )
    write_json(
        tmp_path / "tables/completion.json",
        {
            "schema_version": 1,
            "status": "completed",
            "processing_manifest": file_identity(processing),
            "outputs": {"maves/singles.tsv": file_identity(singles)},
        },
    )
    excluded = (EXCLUDED_ID, "meta_study;nonhuman_target", "Two recorded reasons")
    _gmm_artifacts(
        tmp_path,
        [
            (FITTED_ID, "TRUE", "ko", 2, 2, 2, "NA", "{}"),
            (FAILED_ID, "FALSE", "NA", 1, 1, 1, "zero scaled MAD", "{}"),
        ],
        [
            (FITTED_ID, 1, "p.Ala1Val", 0.8, "ko", "TRUE"),
            (FITTED_ID, 2, "p.Ala1Val", 1.2, "ko", "TRUE"),
            (FITTED_ID, 1, "p.Ala1Val", 7.0, "del", "FALSE"),
            (FAILED_ID, 1, "p.Ala1Val", "NA", "NA", "NA"),
        ],
        [excluded],
    )
    res = tmp_path / "residue_check"
    paths = [
        _tsv(
            res / "dataset_summary.tsv",
            ("dataset_id", *export.RESIDUE_COUNTS, *export.RESIDUE_FRACTIONS),
            [(FITTED_ID, 1, 1, 1, 0, 1.0, 1.0)],
        ),
        _tsv(
            res / "residue_checks.tsv",
            (
                "dataset_id",
                "uniprot_accession",
                "uniprot_position",
                "hgvs_ref_aa",
                "status",
                "effective_status",
                "effective_uniprot_position",
                "offset_applied",
            ),
            [(FITTED_ID, "P12345", 11, "A", "mismatch", "match", 12, "TRUE")],
        ),
    ]
    write_json(
        res / "pipeline_manifest.json",
        {
            "stage": "residue_check",
            "status": "completed",
            "inputs": {
                name: file_identity(tmp_path / "processed" / name)
                for name in ("metadata.tsv", "scores.tsv")
            },
            "outputs": {path.name: file_identity(path) for path in paths},
        },
    )
    return tmp_path


def test_standalone_exports_saved_artifacts(completed_run: Path) -> None:
    completion = json.loads((completed_run / "gmm/completion.json").read_text())
    assert completion["status"] == "study_failures"
    assert completion["failed_study_count"] == 1
    inputs = {
        path: file_identity(path) for path in completed_run.rglob("*") if path.is_file()
    }
    result = subprocess.run(
        [sys.executable, str(Path(export.__file__)), "--outdir", str(completed_run)],
        cwd=completed_run,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    output = completed_run / "portal_export"
    score_sets = {
        row["dataset_id"]: row
        for row in pq.read_table(output / export.SCORE_SETS).to_pylist()
    }
    variants = pq.read_table(output / export.VARIANTS).to_pylist()
    assert {key: row["fit_status"] for key, row in score_sets.items()} == {
        FITTED_ID: "completed",
        FAILED_ID: "failed",
        EXCLUDED_ID: "excluded",
        UNSELECTED_ID: "not_selected",
    }
    assert score_sets[EXCLUDED_ID]["eligibility_reasons"] == [
        "meta_study",
        "nonhuman_target",
    ]
    assert score_sets[FAILED_ID]["failure_reason"] == "zero scaled MAD"
    assert score_sets[FITTED_ID]["completeness_missense"] == 0.5
    assert score_sets[FITTED_ID]["residue_agreement_fraction"] == 1.0
    assert len(variants) == 5
    repeated = next(
        row
        for row in variants
        if row["dataset_id"] == EXCLUDED_ID and row["target_name"] == "Protein A"
    )
    assert (
        repeated["original_score"],
        repeated["original_n"],
        repeated["original_sd"],
    ) == (
        4.0,
        1,
        None,
    )
    fitted = next(
        row
        for row in variants
        if row["dataset_id"] == FITTED_ID and row["position"] == 11
    )
    assert (fitted["original_score"], fitted["original_n"], fitted["original_sd"]) == (
        2.0,
        2,
        0.4,
    )
    assert (fitted["fitted_score"], fitted["fitted_n"]) == (1.0, 2)
    assert (
        fitted["residue_status"],
        fitted["residue_effective_status"],
        fitted["residue_offset_applied"],
    ) == ("mismatch", "match", True)
    assert all(
        row["fitted_score"] is None and row["fitted_n"] == 0
        for row in variants
        if row is not fitted
    )
    assert (
        len({row["target_key"] for row in variants if row["dataset_id"] == EXCLUDED_ID})
        == 2
    )
    assert {path: file_identity(path) for path in inputs} == inputs
    manifest = json.loads((output / "manifest.json").read_text())
    assert manifest["outputs"][export.VARIANTS] == {
        "rows": 5,
        **file_identity(output / export.VARIANTS),
    }
    assert export.export_portal(completed_run) == output


def test_conflicting_original_cells_are_rejected(completed_run: Path) -> None:
    singles = completed_run / "tables/maves/singles.tsv"
    with singles.open("a", newline="", encoding="utf-8") as stream:
        csv.writer(stream, delimiter="\t").writerow(
            (EXCLUDED_ID, "Protein A", "P12345", 9606, 11, "A", "V", 9.0, 1, "NA")
        )
    completion = completed_run / "tables/completion.json"
    saved = json.loads(completion.read_text())
    saved["outputs"]["maves/singles.tsv"] = file_identity(singles)
    write_json(completion, saved)
    with pytest.raises(
        ValueError, match=f"Conflicting original scores for {EXCLUDED_ID}"
    ):
        export.export_portal(completed_run)
    assert not (completed_run / "portal_export").exists()


def test_changed_input_preserves_previous_export(completed_run: Path) -> None:
    output = export.export_portal(completed_run)
    old_manifest = (output / "manifest.json").read_bytes()
    with (completed_run / "processed/metadata.tsv").open("a") as stream:
        stream.write("changed\n")
    with pytest.raises(ValueError, match="processed/metadata.tsv differs"):
        export.export_portal(completed_run)
    assert (output / "manifest.json").read_bytes() == old_manifest


def test_missing_input_names_the_required_file(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="processed/processing_manifest.json"):
        export.export_portal(tmp_path)
    assert not (tmp_path / "portal_export").exists()


def test_rebuilt_tables_recover_prefixed_matrices_from_saved_fits(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source = tmp_path / "ingest/current/mavedb_dump"
    shutil.copytree(FIXTURE, source)
    variants = [
        ("NP_009225.1:p.Ala1Val", 1, 0.5),
        ("NP_009225.1:p.Ala1Val", 3, 1.5),
        ("NP_009225.1:p.Ala1_Gly2del", 9, 99.0),
        ("NP_009225.1:p.=", 9, 99.0),
    ]
    with (source / "csv/urn-mavedb-synthetic-a-1.scores.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(("accession", "hgvs_nt", "hgvs_pro", "score"))
        writer.writerows(
            (f"{FITTED_ID}#{index}", "", hgvs, original)
            for index, (hgvs, original, _) in enumerate(variants, 1)
        )
    ingest = source.parent / "manifest.json"
    write_json(
        ingest,
        {
            "archive_sha256": "1" * 64,
            "source": "fixture://export",
            "counts": {"score_files": 4},
        },
    )
    taxonomy = source / "taxcat.dmp"
    processed = tmp_path / "processed"
    with monkeypatch.context() as older:
        # Recreate the original export, where the filter saw the entire HGVS.
        older.setattr(processing, "PROTEIN_REFERENCE_PREFIX", re.compile(r"(?!)"))
        processing.process_mavedb(
            source,
            processed,
            taxonomy_path=taxonomy,
            ingest_manifest_path=ingest,
            compatibility_tables=False,
        )
        generate_tables.generate_tables(
            source, processed, taxonomy, tmp_path / "tables"
        )
    old_singles = tmp_path / "tables/maves/singles.tsv"
    assert FITTED_ID not in old_singles.read_text()
    _gmm_artifacts(
        tmp_path,
        [(FITTED_ID, "TRUE", "ko", 4, 4, 4, "NA", "{}")],
        [
            (FITTED_ID, index, hgvs, fitted, "ko", "TRUE")
            for index, (hgvs, _, fitted) in enumerate(variants, 1)
        ],
        [],
    )
    saved = {
        path: file_identity(path)
        for folder in (processed, tmp_path / "gmm", tmp_path / "tables")
        for path in folder.rglob("*")
        if path.is_file()
    }

    rebuilt = tmp_path / "tables-hgvs"
    generate_tables.generate_tables(source, processed, taxonomy, rebuilt)
    with pytest.raises(ValueError, match="pass their directory with --tables-dir"):
        export.export_portal(tmp_path)
    result = subprocess.run(
        [
            sys.executable,
            str(Path(export.__file__)),
            "--outdir",
            str(tmp_path),
            "--tables-dir",
            str(rebuilt),
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    output = tmp_path / "portal_export"
    rows = [
        row
        for row in pq.read_table(output / export.VARIANTS).to_pylist()
        if row["dataset_id"] == FITTED_ID
    ]
    assert len(rows) == 1
    cell = rows[0]
    assert (cell["position"], cell["wt"], cell["mut"]) == (1, "A", "V")
    assert (cell["original_score"], cell["original_n"]) == (2.0, 2)
    assert (cell["fitted_score"], cell["fitted_n"]) == (1.0, 2)
    assert {path: file_identity(path) for path in saved} == saved
    manifest = json.loads((output / "manifest.json").read_text())
    assert manifest["inputs"]["tables-hgvs/maves/singles.tsv"] == file_identity(
        rebuilt / "maves/singles.tsv"
    )


@nextflow_required
def test_nextflow_runs_export_by_default_with_completed_inputs(tmp_path: Path) -> None:
    pipeline = OfflinePipeline(tmp_path)
    assert "MAVEDB_PORTAL_EXPORT" not in pipeline.run()
    assert not (pipeline.output / "portal_export").exists()
    original = pipeline.generations()
    _gmm_artifacts(
        pipeline.output,
        [(FITTED_ID, "TRUE", "ko", 2, 2, 2, "NA", "{}")],
        [(FITTED_ID, 1, "p.Ala1Val", 0.8, "ko", "TRUE")],
        [],
    )
    assert pipeline.run("--run_portal_export", "false") == set()
    assert not (pipeline.output / "portal_export").exists()
    assert pipeline.run() == {"MAVEDB_PORTAL_EXPORT"}
    assert pipeline.generations() == original
    variants = pq.read_table(
        pipeline.output / "portal_export" / export.VARIANTS
    ).to_pylist()
    assert any(
        row["dataset_id"] == FITTED_ID and row["fitted_score"] == 0.8
        for row in variants
    )
