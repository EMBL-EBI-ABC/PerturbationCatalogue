"""Regression tests for the canonical-table MaveDB QC analysis."""

from __future__ import annotations

import csv
import importlib.util
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest

ANALYSIS_DIR = Path(__file__).resolve().parents[2] / "analysis"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


qc = _load_module("mavedb_mave_qc_data", ANALYSIS_DIR / "_mave_qc.py")
plotting = _load_module("mavedb_mave_qc_plotting", ANALYSIS_DIR / "mave_qc.py")


def test_organism_labels_preserve_bracketed_taxonomic_names() -> None:
    assert (
        plotting._organism_label("[Clostridium] innocuum") == "[Clostridium] innocuum"
    )
    assert plotting._organism_label("Homo sapiens") == "Homo sapiens"
    assert plotting._organism_label("[null,null]") == "Unknown / multiple targets"
    assert plotting._organism_label(None) == "Unknown"


SCORE_COLUMNS = [
    "dataset_id",
    "source_row",
    "variant_num",
    "source_accession",
    "hgvs_nt",
    "hgvs_pro",
    "hgvs_splice",
    "is_simple_p",
    "ref_aa_abbr",
    "ref_aa_sym",
    "position",
    "alt_aa_abbr",
    "alt_aa_sym",
    "wt_mut",
    "score",
    "score_raw",
]
META_COLUMNS = [
    "dataset_id",
    "experiment_id",
    "experiment_set_id",
    "target_name",
    "target_category",
    "taxid",
    "organism",
    "kingdom",
    "analysis_types",
    "primary_analysis",
    "meta_study",
    "n_variants",
    "n_scored_variants",
    "n_analyzed_variants",
    "n_subs",
    "n_positions",
    "single_mutations",
    "multiple_mutations",
    "wt_mutants",
    "completeness",
    "completeness_missense",
    "coverage_50",
    "coverage_75",
    "coverage_100",
    "coverage_nonsense",
    "coverage_synonymous",
    "stop_proportion",
    "del_proportion",
    "synonymous_proportion",
    "mean_muts",
    "mean_backgrounds",
]
SINGLES_COLUMNS = [
    "score_urn",
    "experiment_set_urn",
    "experiment_urn",
    "target_name",
    "identifier_uniprot",
    "taxid",
    "organism",
    "position",
    "wt",
    "mut",
    "score",
    "n",
    "sd",
]


def _write_table(path: Path, columns: list[str], rows: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def _urn(number: int, experiment: str = "a", score_set: int = 1) -> str:
    return f"urn:mavedb:{number:08d}-{experiment}-{score_set}"


def _metadata(
    number: int,
    *,
    experiment: str = "a",
    target: str = "GENE",
    organism: str = "Homo sapiens",
    primary: str = "maves",
    meta_study: bool = False,
    n: int = 3,
    multiple: bool = False,
    single: bool = True,
    wt_mutants: bool = False,
) -> dict[str, str]:
    dataset_id = _urn(number, experiment)
    return {
        "dataset_id": dataset_id,
        "experiment_id": f"urn:mavedb:{number:08d}-{experiment}",
        "experiment_set_id": f"urn:mavedb:{number:08d}",
        "target_name": target,
        "target_category": "regulatory" if primary == "mpras" else "protein_coding",
        "taxid": "9606" if organism == "Homo sapiens" else "NA",
        "organism": organism,
        "kingdom": "Eukaryota" if organism != "NA" else "NA",
        "analysis_types": f'["{primary}"]',
        "primary_analysis": primary,
        "meta_study": str(meta_study).upper(),
        "n_variants": str(n),
        "n_scored_variants": str(n),
        "n_analyzed_variants": str(n),
        "n_subs": "3",
        "n_positions": "3",
        "single_mutations": str(single).upper(),
        "multiple_mutations": str(multiple).upper(),
        "wt_mutants": str(wt_mutants).upper(),
        "completeness": "0.5",
        "completeness_missense": "0.5",
        "coverage_50": "0.5",
        "coverage_75": "0.25",
        "coverage_100": "0.1",
        "coverage_nonsense": "0.0",
        "coverage_synonymous": "0.0",
        "stop_proportion": "0.0",
        "del_proportion": "0.0",
        "synonymous_proportion": "0.0",
        "mean_muts": "NA",
        "mean_backgrounds": "NA",
    }


def _score(
    number: int,
    source_row: int,
    hgvs_pro: str,
    score: str,
    *,
    experiment: str = "a",
) -> dict[str, str]:
    return {
        "dataset_id": _urn(number, experiment),
        "source_row": str(source_row),
        "variant_num": str(source_row),
        "source_accession": "NA",
        "hgvs_nt": "NA",
        "hgvs_pro": hgvs_pro,
        "hgvs_splice": "NA",
        "is_simple_p": "TRUE",
        "ref_aa_abbr": "Ala",
        "ref_aa_sym": "A",
        "position": "1",
        "alt_aa_abbr": "Val",
        "alt_aa_sym": "V",
        "wt_mut": "FALSE",
        "score": score,
        "score_raw": "NA",
    }


def _inputs(
    tmp_path: Path,
    score_rows: list[dict[str, str]],
    metadata_rows: list[dict[str, str]],
    singles_rows: list[dict[str, str]] | None = None,
):
    scores_path = tmp_path / "scores.tsv"
    metadata_path = tmp_path / "metadata.tsv"
    singles_path = tmp_path / "singles.tsv"
    _write_table(scores_path, SCORE_COLUMNS, score_rows)
    _write_table(metadata_path, META_COLUMNS, metadata_rows)
    _write_table(singles_path, SINGLES_COLUMNS, singles_rows or [])
    return scores_path, metadata_path, singles_path


def _qc_fixture(tmp_path: Path):
    rows = [
        _score(1, 1, "p.Ala1Val", "1.0"),
        _score(1, 2, "p.Ala1Val", "3.0"),
        _score(1, 3, "p.Ala1Val", "inf"),
        _score(1, 4, "p.Ala2Val", "2.0"),
        _score(1, 5, "p.Ala2Val", "bad"),
        _score(1, 6, "p.Ala3Val", "8.0"),
        _score(1, 7, "p.Ala4Val", "NA"),
        _score(1, 8, "NA", "6.0"),
        _score(1, 1, "p.Ala1Val", "4.0", experiment="b"),
        _score(1, 2, "p.Ala2Val", "5.0", experiment="b"),
        _score(1, 3, "p.Ala3Val", "8.0", experiment="b"),
        _score(1, 4, "p.Ala4Val", "11.0", experiment="b"),
        *[_score(3, i, f"p.Ala{i}Val", "4.0", experiment="c") for i in range(1, 5)],
        _score(4, 1, "p.Ala1Val", "7.0", experiment="d"),
        _score(4, 2, "p.Ala5Val", "8.0", experiment="d"),
        _score(5, 1, "p.Ala1Val", "9.0", experiment="0"),
        _score(5, 2, "p.Ala2Val", "8.0", experiment="0"),
        _score(6, 1, "p.Ala1Val", "1.0", experiment="f"),
        _score(6, 2, "p.Ala2Val", "2.0", experiment="f"),
        _score(7, 1, "p.Ala1Val", "1.0", experiment="a"),
        _score(7, 2, "p.Ala2Val", "2.0", experiment="a"),
    ]
    meta = [
        _metadata(1, n=4),
        _metadata(1, experiment="b", n=4, wt_mutants=True),
        _metadata(3, experiment="c", n=4),
        _metadata(4, experiment="d", n=2),
        _metadata(5, experiment="0", meta_study=True, n=2),
        _metadata(6, experiment="f", primary="mpras", target="REGULATORY", n=2),
        _metadata(
            7,
            target='["TP53","TP53"]',
            organism="[null,null]",
            n=2,
        ),
    ]
    singles = [
        {
            "score_urn": _urn(1),
            "experiment_set_urn": "urn:mavedb:00000001",
            "experiment_urn": "urn:mavedb:00000001-a",
            "target_name": "GENE",
            "identifier_uniprot": "P00001",
            "taxid": "9606",
            "organism": "Homo sapiens",
            "position": "1",
            "wt": wt,
            "mut": mut,
            "score": score,
            "n": "1",
            "sd": "NA",
        }
        for wt, mut, score in (("A", "A", "1"), ("A", "V", "2"), ("W", "W", "4"))
    ]
    return _inputs(tmp_path, rows, meta, singles)


def test_qc_selection_pairwise_correlations_and_target_ambiguity(
    tmp_path: Path,
) -> None:
    scores_path, metadata_path, singles_path = _qc_fixture(tmp_path)

    data = qc.prepare_qc_data(scores_path, metadata_path, singles_path, chunk_size=2)

    correlations = data["score_set_correlation"]
    expected_pair = correlations.loc[
        (correlations["set_1"] == _urn(1)) & (correlations["set_2"] == _urn(1, "b"))
    ]
    assert len(expected_pair) == 1
    # Duplicate h1 measurements in set 1 average to 2. Pairwise-complete vectors
    # are then [2, 2, 8] and [4, 5, 8] (the missing h4 score is omitted).
    assert expected_pair.iloc[0]["pearson"] == pytest.approx(14 / math.sqrt(208))
    assert expected_pair.iloc[0]["spearman"] == pytest.approx(math.sqrt(3) / 2)
    assert expected_pair.iloc[0]["match_type"] == "Same Study"
    assert not correlations["set_1"].isin({_urn(5), _urn(6), _urn(7)}).any()
    assert not correlations["set_2"].isin({_urn(5), _urn(6), _urn(7)}).any()
    # Constant scores and only one overlapping variant yield undefined values.
    assert not correlations["set_1"].isin({_urn(3), _urn(4)}).any()
    assert not correlations["set_2"].isin({_urn(3), _urn(4)}).any()

    datasets = data["datasets"]
    mave_dataset_counts = datasets.loc[
        datasets["name"].isin({"score_urn", "meta_score_urn"}), "n"
    ]
    assert mave_dataset_counts.sum() == 6

    per_gene = data["data_per_gene"].set_index("target_name")
    assert '["TP53","TP53"]' not in per_gene.index
    gene = per_gene.loc["GENE"]
    assert gene["score_sets"] == 4
    assert gene["meta_analyses"] == 1
    assert gene["measurements"] == 16

    wt_values = (
        data["completeness"]
        .loc[data["completeness"]["metric"] == "wt_mutants"]
        .set_index("score_urn")["value"]
    )
    assert float(wt_values[_urn(1)]) == 0.0
    assert float(wt_values[_urn(1, "b")]) == 1.0

    per_variant = data["data_per_variant"]
    variant = per_variant.loc[
        (per_variant["target_name"] == "GENE")
        & (per_variant["hgvs_pro"] == "p.Ala1Val")
    ].iloc[0]
    assert variant["score_sets"] == 4
    assert variant["measurements"] == 5
    assert "NA" not in set(per_variant["hgvs_pro"])
    second_variant = per_variant.loc[
        (per_variant["target_name"] == "GENE")
        & (per_variant["hgvs_pro"] == "p.Ala2Val")
    ].iloc[0]
    assert second_variant["measurements"] == 3


def test_blosum100_study_correlation_uses_exact_matrix_values(
    tmp_path: Path,
) -> None:
    scores_path, metadata_path, singles_path = _qc_fixture(tmp_path)
    data = qc.prepare_qc_data(scores_path, metadata_path, singles_path)

    result = data["study_evo_correlation"]
    assert result["score_urn"].tolist() == [_urn(1)]
    # Biostrings BLOSUM100 cells are A/A=8, A/V=-2, W/W=17.
    assert result.iloc[0]["estimate"] == pytest.approx(
        np.corrcoef([1.0, 2.0, 4.0], [8.0, -2.0, 17.0])[0, 1]
    )
    assert result.iloc[0]["n_positions"] == 3
    assert result.iloc[0]["n_subs"] == 3


def test_qc_results_do_not_depend_on_score_chunk_size(tmp_path: Path) -> None:
    scores_path, metadata_path, singles_path = _qc_fixture(tmp_path)
    small = qc.prepare_qc_data(scores_path, metadata_path, singles_path, chunk_size=2)
    large = qc.prepare_qc_data(scores_path, metadata_path, singles_path, chunk_size=100)

    assert small.keys() == large.keys()
    for name in small:
        pd.testing.assert_frame_equal(
            small[name].reset_index(drop=True),
            large[name].reset_index(drop=True),
            check_dtype=False,
            check_exact=False,
            rtol=1e-12,
            atol=1e-12,
        )


def test_duplicate_metadata_dataset_id_is_rejected(tmp_path: Path) -> None:
    scores_path, metadata_path, singles_path = _qc_fixture(tmp_path)
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False)
    metadata = pd.concat([metadata, metadata.iloc[[0]]], ignore_index=True)
    metadata.to_csv(metadata_path, sep="\t", index=False, lineterminator="\n")

    with pytest.raises(ValueError, match="duplicate"):
        qc.prepare_qc_data(scores_path, metadata_path, singles_path)


def test_cli_defaults_resolve_to_processed_outputs_from_module_path(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    args = plotting._parser().parse_args([])
    mavedb_dir = Path(plotting.__file__).resolve().parents[1]

    assert args.scores == mavedb_dir / "output" / "processed" / "scores.tsv"
    assert args.metadata == mavedb_dir / "output" / "processed" / "metadata.tsv"
    assert args.singles == mavedb_dir / "output" / "processed" / "maves" / "singles.tsv"
    assert args.output == mavedb_dir / "output" / "figures" / "maves" / "qc"
