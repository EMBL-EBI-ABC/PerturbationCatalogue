"""End-to-end native-input and publication checks for GMM validation."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from numpy.testing import assert_allclose

from data_sources.mavedb.analysis import _reference_io
from data_sources.mavedb.analysis import mave_gmm_validation as cli

CLI = Path(cli.__file__).resolve()


def _write(path: Path, rows: list[dict]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False, na_rep="NA")
    return path


@pytest.fixture
def validation_files(tmp_path: Path) -> dict[str, Path]:
    metadata, scores, source, params = [], [], [], []
    variants = [
        ("p.Ala1Gly", -2.0, 0.2, False),
        ("p.Ala2Gly", 1.0, 1.0, False),
        ("p.Ala3=", 1.0, 1.0, False),
        ("p.Ala4Ter", -3.0, 0.0, False),
        ("p.=", 1.0, 1.0, True),
        ("p.Ala1Gly", -1.0, 0.3, False),
    ]
    for urn, protein, taxid in (
        ("a", "P1", 9606),
        ("mouse", "P2", 10090),
        ("nohit", "P3", 9606),
    ):
        metadata.append(
            {
                "dataset_id": urn,
                "experiment_id": f"{urn}:experiment",
                "experiment_set_id": f"{urn}:study",
                "identifier_uniprot": protein,
                "target_name": protein,
                "organism": "Homo sapiens" if taxid == 9606 else "Mus musculus",
                "taxid": taxid,
                "primary_analysis": "maves",
                "meta_study": False,
                "offset_uniprot": 0,
            }
        )
        params.append(
            {
                "score_urn": urn,
                "model": "neut",
                "top_model": True,
                "sigma_neut": 0.1,
                "median": 0.0,
                "mad": 1.0,
            }
        )
        for source_row, (hgvs, raw, weight, wt) in enumerate(variants, 1):
            source.append(
                {
                    "dataset_id": urn,
                    "source_row": source_row,
                    "hgvs_pro": hgvs,
                    "score": raw,
                    "wt_mut": wt,
                }
            )
            scores.append(
                {
                    "score_urn": urn,
                    "dataset_id": urn,
                    "source_row": source_row,
                    "model": "neut",
                    "top_model": True,
                    "hgvs_nt": "NA",
                    "hgvs_pro": hgvs,
                    "s": raw,
                    "w": weight,
                    "mode_density": "neut" if weight == 1 else "del",
                }
            )
    _write(tmp_path / "native/score0.tsv", scores)
    _write(tmp_path / "native/fitted_params0.tsv", params)
    return {
        "gmm-dir": tmp_path / "native",
        "metadata": _write(tmp_path / "metadata.tsv", metadata),
        "source-scores": _write(tmp_path / "scores.tsv", source),
        "clinvar": _write(
            tmp_path / "clinvar.tsv",
            [
                {
                    "uniprotAccessions": "P1",
                    "aminoAcidPosition": position,
                    "referenceAminoAcid": "A",
                    "alternateAminoAcid": "G",
                    "clinicalSignificances": label,
                }
                for position, label in ((1, "pathogenic"), (2, "benign"))
            ],
        ),
        "gwas": _write(
            tmp_path / "gwas.tsv",
            [
                {
                    "uniprotAccessions": protein,
                    "aminoAcidPosition": 1,
                    "referenceAminoAcid": "A",
                    "alternateAminoAcid": "G",
                    "position": 999,
                    "studyId": study,
                    "beta": 0.1,
                    "pValueMantissa": 1,
                    "pValueExponent": -9,
                }
                for protein, study in (
                    ("P1", "GWAS1"),
                    ("P1", "GWAS2"),
                    ("P2", "MOUSE"),
                )
            ],
        ),
    }


def _args(files: dict[str, Path], output: Path) -> list[str]:
    return [
        part for key, value in files.items() for part in (f"--{key}", str(value))
    ] + ["--out", str(output), "--no-plots"]


def test_complete_cli_from_another_directory(validation_files, tmp_path):
    output = tmp_path / "report"
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    result = subprocess.run(
        [sys.executable, str(CLI), *_args(validation_files, output)],
        cwd=elsewhere,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    manifest = json.loads((output / "manifest.json").read_text())
    assert set(manifest["tables"]) == set(cli.TABLE_NAMES)
    assert manifest["input_coverage"]["fitted_observations"] == 18
    assert manifest["settings"]["plots"] is False
    assert len(manifest["inputs"]) == 6
    assert all(len(value) == 64 for value in manifest["inputs"].values())
    for name in cli.TABLE_NAMES:
        table = pd.read_csv(output / f"{name}.tsv", sep="\t")
        assert len(table) == manifest["tables"][name]
    summary = pd.read_csv(output / "auc_summary.tsv", sep="\t")
    assert set(summary.loc[summary.benchmark == "gwas", "score_urn"]) == {"a", "all"}
    matches = pd.read_csv(output / "clinvar_matches.tsv", sep="\t")
    assert len(matches) == 3
    gwas = pd.read_csv(output / "gwas_matches.tsv", sep="\t")
    assert set(gwas.score_urn) == {"a", "nohit"}
    assert gwas.loc[gwas.study_id == "GWAS1", "position"].eq(1).all()
    controls = (output / "controls.tsv").read_text()
    assert "TRUE" in controls and "FALSE" in controls


def test_missing_reference_preserves_previous_report(validation_files, tmp_path):
    output = tmp_path / "report"
    args = _args(validation_files, output)
    assert cli.main(args) == 0
    before = {
        path.name: path.read_bytes() for path in output.iterdir() if path.is_file()
    }
    validation_files["gwas"].unlink()
    assert cli.main(args) == 1
    assert before == {
        path.name: path.read_bytes() for path in output.iterdir() if path.is_file()
    }


def test_rerun_removes_managed_figures_preserves_unrelated(validation_files, tmp_path):
    output = tmp_path / "report"
    output.mkdir()
    figures = output / "figures"
    figures.mkdir()
    obsolete = figures / "distributions.pdf"
    obsolete.write_text("old figure")
    unrelated = output / "notes.txt"
    unrelated.write_text("keep")
    assert cli.main(_args(validation_files, output)) == 0
    assert not obsolete.exists()
    assert unrelated.read_text() == "keep"


def test_publish_failure_rolls_back_previous_report(
    validation_files, tmp_path, monkeypatch
):
    output = tmp_path / "report"
    args = _args(validation_files, output)
    assert cli.main(args) == 0
    before = {
        path.name: path.read_bytes() for path in output.iterdir() if path.is_file()
    }
    replace = _reference_io.os.replace
    failed = False

    def fail_once(source, destination):
        nonlocal failed
        if Path(destination) == output / "ctrl_roc.tsv" and not failed:
            failed = True
            raise OSError("injected publication failure")
        return replace(source, destination)

    monkeypatch.setattr(_reference_io.os, "replace", fail_once)
    assert cli.main(args) == 1
    assert failed
    assert before == {
        path.name: path.read_bytes() for path in output.iterdir() if path.is_file()
    }


def test_default_inputs_are_root_relative(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    args = cli._parser().parse_args(["--gmm-dir", "native"])
    assert args.metadata == cli.MAVEDB_ROOT / "output/processed/metadata.tsv"
    assert args.source_scores == cli.MAVEDB_ROOT / "output/processed/scores.tsv"
    assert (
        args.clinvar
        == cli.MAVEDB_ROOT / "output/variant_data/mave_clinvar_variants.tsv"
    )
    assert args.gwas == cli.MAVEDB_ROOT / "output/variant_data/mave_gwas_variants.tsv"
    assert args.gmm_dir == Path("native")


def test_preflight_rejects_output_overwriting_input(validation_files, tmp_path):
    original = validation_files["clinvar"].read_bytes()
    colliding = tmp_path / "clinvar_matches.tsv"
    colliding.write_bytes(original)
    validation_files["clinvar"] = colliding
    assert cli.main(_args(validation_files, tmp_path)) == 1
    assert colliding.read_bytes() == original


def test_all_three_benchmarks_match_original_r(validation_files, tmp_path):
    original = cli.REPOSITORY_ROOT.parent / "ot_perturbation_catalog_mave_experiments"
    rscript = shutil.which("Rscript")
    if not rscript or not (original / "analysis/mave_gmm_validation.R").is_file():
        pytest.skip("Original R repository and Rscript required for parity check")
    packages = subprocess.run(
        [
            rscript,
            "--vanilla",
            "-e",
            'quit(status=if(all(vapply(c("dplyr","tidyr","purrr","readr"),requireNamespace,logical(1),quietly=TRUE))) 0 else 1)',
        ],
        capture_output=True,
    )
    if packages.returncode:
        pytest.skip("Original R benchmark packages are unavailable")
    args = cli._parser().parse_args(_args(validation_files, tmp_path / "python"))
    inputs = cli.load_inputs(
        metadata=args.metadata,
        gmm_dir=args.gmm_dir,
        source_scores=args.source_scores,
        clinvar=args.clinvar,
        gwas=args.gwas,
    )
    normalized = tmp_path / "normalized"
    normalized.mkdir()
    frames = {
        "scores": inputs.scores.drop(
            columns=["identifier_uniprot"], errors="ignore"
        ).assign(single_mutant=True),
        "params": inputs.params,
        "meta": inputs.meta,
        "clinvar": inputs.clinvar,
        "gwas": inputs.gwas.rename(
            columns={
                "identifier_uniprot": "uniprotAccessions",
                "position": "aminoAcidPosition",
                "wt": "referenceAminoAcid",
                "mut": "alternateAminoAcid",
                "study_id": "studyId",
                "pvalue_mantissa": "pValueMantissa",
                "pvalue_exponent": "pValueExponent",
            }
        ),
    }
    for name, frame in frames.items():
        cli._write_table(frame, normalized / f"{name}.tsv")
    reference = tmp_path / "r"
    result = subprocess.run(
        [
            rscript,
            "--vanilla",
            str(Path(__file__).with_name("validation_reference.R")),
            str(original),
            str(normalized),
            str(reference),
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    tables = cli.run(args)
    for name in ("ctrl_roc", "clinvar_roc", "gwas_roc"):
        expected = pd.read_csv(reference / f"{name}.tsv", sep="\t")
        actual = tables[name].assign(score_type=tables[name]["score_type"].astype(str))
        columns = expected.columns.tolist()
        assert set(columns).issubset(actual.columns)
        order = ["score_type", "score_urn", "thresh"]
        expected = expected.sort_values(order).reset_index(drop=True)
        actual = actual.loc[:, columns].sort_values(order).reset_index(drop=True)
        assert actual[["score_type", "score_urn"]].to_dict("records") == expected[
            ["score_type", "score_urn"]
        ].to_dict("records")
        numeric = [
            column for column in columns if column not in ("score_type", "score_urn")
        ]
        assert_allclose(
            actual[numeric].to_numpy(dtype=float),
            expected[numeric].to_numpy(dtype=float),
            rtol=1e-10,
            atol=1e-12,
            equal_nan=True,
        )
