"""Offline validation-stage integration with synthetic, precompleted GMM fits."""

from __future__ import annotations

import json
from pathlib import Path
import shutil

import pandas as pd
import pytest

from data_sources.mavedb.analysis._gmm_pipeline import (
    collect_batches,
    file_identity,
    write_json,
)
from data_sources.mavedb.tests.pipeline.nextflow_reuse_tests import (
    OfflinePipeline,
    PIPELINE,
    _fake_batches,
    _gmm_params,
    pytestmark,
)
from data_sources.mavedb.scripts import pipeline_runtime as runtime
from data_sources.mavedb.scripts.package_gmm_outputs import package_outputs


def _completed_validation_inputs(pipeline: OfflinePipeline) -> tuple[Path, Path]:
    """Create a portable, fully checksummed fit bundle without any sampler."""
    processed = pipeline.processed
    assert processed is not None
    plan = pipeline.root / "synthetic-plan.json"
    urn = "urn:mavedb:00000001-a-1"
    source = pd.read_csv(processed / "scores.tsv", sep="\t", keep_default_na=False)
    write_json(
        plan,
        {
            "schema_version": 1,
            "status": "batch_plan",
            "configuration": runtime.gmm_configuration(_gmm_params(pipeline)),
            "implementation": {},
            "inputs": {
                "scores": file_identity(processed / "scores.tsv"),
                "metadata": file_identity(processed / "metadata.tsv"),
            },
            "batch_count": 1,
            "assignments": [[1, urn, len(source)]],
        },
    )
    batches = _fake_batches(pipeline.root / "fake-batches", plan)
    batch = batches[0]
    summary_path = batch / "summary.json"
    summary = json.loads(summary_path.read_text())
    scores = pd.DataFrame(
        {
            "dataset_id": source.dataset_id,
            "score_urn": source.dataset_id,
            "source_row": source.source_row,
            "hgvs_pro": source.hgvs_pro,
            "model": "neut",
            "top_model": True,
            "s": source.score,
            "w": source.score,
            "mode_density": "neut",
        }
    )
    params = pd.DataFrame(
        [
            {
                "dataset_id": urn,
                "score_urn": urn,
                "model": "neut",
                "top_model": True,
                "sigma_neut": 0.1,
                "median": 0.0,
                "mad": 1.0,
            }
        ]
    )
    for name, frame in (("scores", scores), ("params", params)):
        record = summary["outputs"][name]
        destination = batch / record["path"]
        frame.to_csv(destination, sep="\t", index=False)
        record.update(file_identity(destination))
    summary["score_rows_written"] = len(source)
    write_json(summary_path, summary)
    collected = pipeline.root / "collected"
    collect_batches(plan, batches, collected)
    package_outputs(collected, pipeline.output / "gmm")

    clinvar = pipeline.root / "clinvar reference.tsv"
    gwas = pipeline.root / "gwas reference.tsv"
    variant = {
        "uniprotAccessions": "P63279",
        "aminoAcidPosition": 27,
        "referenceAminoAcid": "V",
        "alternateAminoAcid": "D",
    }
    pd.DataFrame([variant | {"clinicalSignificances": "pathogenic"}]).to_csv(
        clinvar, sep="\t", index=False
    )
    pd.DataFrame(
        [
            variant
            | {
                "studyId": "synthetic-validation-contract",
                "beta": 0.1,
                "pValueMantissa": 1,
                "pValueExponent": -9,
            }
        ]
    ).to_csv(gwas, sep="\t", index=False)
    return clinvar, gwas


def test_validation_runs_reuses_and_reruns_without_fitting(tmp_path: Path) -> None:
    pipeline = OfflinePipeline(tmp_path, processed=PIPELINE / "assets/gmm-smoke")
    clinvar, gwas = _completed_validation_inputs(pipeline)
    arguments = (
        "--run_validation",
        "--validation_clinvar",
        str(clinvar),
        "--validation_gwas",
        str(gwas),
        "--validation_no_plots",
    )
    assert pipeline.run(*arguments) == {
        "IMPORT_MAVEDB_TAXONOMY",
        "IMPORT_MAVEDB_VARIANTS",
        "PACKAGE_MAVEDB_REFERENCES",
        "MAVEDB_GMM_VALIDATION",
    }
    original = pipeline.generations()
    output = pipeline.output / "validation"
    for name in (
        "controls",
        "clinvar_matches",
        "gwas_matches",
        "ctrl_roc",
        "clinvar_roc",
        "gwas_roc",
        "auc_summary",
        "counts",
    ):
        assert (output / f"{name}.tsv").is_file()
    manifest = json.loads((output / "manifest.json").read_text())
    assert manifest["input_coverage"]["fitted_observations"] == 500
    assert manifest["settings"]["plots"] is False
    assert not pd.read_csv(output / "clinvar_matches.tsv", sep="\t").empty
    assert not pd.read_csv(output / "gwas_matches.tsv", sep="\t").empty

    shutil.rmtree(pipeline.work)
    shutil.rmtree(tmp_path / ".nextflow/cache", ignore_errors=True)
    assert pipeline.run(*arguments) == set()
    assert pipeline.generations() == original
    # A later run can omit validation entirely without repeating reference flags.
    assert pipeline.run() == set()
    assert pipeline.generations() == original
    assert pipeline.run(*arguments, "--rerun", "validation") == {
        "MAVEDB_GMM_VALIDATION"
    }
    regenerated = pipeline.generations()
    assert regenerated["validation"] != original["validation"]
    for stage in ("process", "gmm", "merge"):
        assert regenerated[stage] == original[stage]

    # References are registered products; changed imports require rebuilding
    # that bundle and validation, while canonical data and fits remain reusable.
    gwas.write_text(gwas.read_text().replace("\t0.1\t", "\t0.2\t"))
    with pytest.raises(AssertionError, match="references"):
        pipeline.run(*arguments)
    assert (
        "Submitted process >"
        not in (tmp_path / f"stdout-{pipeline.runs}.log").read_text()
    )
    assert pipeline.generations() == regenerated
    submitted = pipeline.run(*arguments, "--rerun", "references,validation")
    assert "MAVEDB_GMM_VALIDATION" in submitted
    assert "PACKAGE_MAVEDB_REFERENCES" in submitted
    assert not submitted & {"FIT_GMM_BATCH", "PROCESS_MAVEDB", "PACKAGE_GMM_OUTPUTS"}
    for stage in ("process", "gmm", "merge"):
        assert pipeline.generations()[stage] == original[stage]

    # Exercise figure options through the real module as well as table-only mode.
    plot_arguments = (
        *arguments[1:-1],
        "--validation_formats",
        "png",
        "--validation_dpi",
        "72",
        "--rerun",
        "validation",
    )
    assert pipeline.run(*plot_arguments) == {"MAVEDB_GMM_VALIDATION"}
    assert len(list((output / "figures").glob("*.png"))) == 10
    assert not list((output / "figures").glob("*.pdf"))
    for stage in ("process", "gmm", "merge"):
        assert pipeline.generations()[stage] == original[stage]


def test_partial_validation_reference_pair_fails_before_submitting_tasks(
    tmp_path: Path,
) -> None:
    pipeline = OfflinePipeline(tmp_path, processed=PIPELINE / "assets/gmm-smoke")
    clinvar = tmp_path / "clinvar.tsv"
    clinvar.write_text(
        "uniprotAccessions\tclinicalSignificances\taminoAcidPosition\t"
        "referenceAminoAcid\talternateAminoAcid\n"
    )
    with pytest.raises(AssertionError, match="validation_gwas"):
        pipeline.run("--run_validation", "--validation_clinvar", str(clinvar))
    log = (tmp_path / "stdout-1.log").read_text()
    assert "Submitted process >" not in log
    assert not (pipeline.output / "gmm-plan").exists()


def test_invalid_validation_reference_header_fails_before_submitting_tasks(
    tmp_path: Path,
) -> None:
    pipeline = OfflinePipeline(tmp_path, processed=PIPELINE / "assets/gmm-smoke")
    reference = tmp_path / "wrong.tsv"
    reference.write_text("wrong_column\nvalue\n")
    with pytest.raises(AssertionError, match="columns"):
        pipeline.run(
            "--run_validation",
            "--validation_clinvar",
            str(reference),
            "--validation_gwas",
            str(reference),
        )
    log = (tmp_path / "stdout-1.log").read_text()
    assert "Submitted process >" not in log
    assert not (pipeline.output / "gmm-plan").exists()
