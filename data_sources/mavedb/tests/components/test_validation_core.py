from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from data_sources.mavedb.analysis._validation_core import evaluate_validation


def _score(
    urn: str,
    row: str,
    *,
    s: float,
    w: float,
    position: int | None,
    uniprot: str | None,
    wt_mut: bool = False,
    synonymous_mut: bool = False,
    nonsense_mut: bool = False,
) -> dict[str, object]:
    return {
        "score_urn": urn,
        "dataset_id": f"dataset-{urn}",
        "source_row": row,
        "hgvs_pro": f"p.{row}",
        "s": s,
        "w": w,
        "mode_density": "neutral",
        "wt_mut": wt_mut,
        "synonymous_mut": synonymous_mut,
        "nonsense_mut": nonsense_mut,
        "position": position,
        "wt": "A" if position is not None else None,
        "mut": "V" if position is not None else None,
        "identifier_uniprot": uniprot,
    }


def _inputs() -> tuple[pd.DataFrame, ...]:
    scores = pd.DataFrame(
        [
            _score("A", "a1", s=-2, w=0.2, position=1, uniprot="P1", nonsense_mut=True),
            _score("A", "a2", s=-1, w=0.8, position=2, uniprot="P1", wt_mut=True),
            _score("A", "a3", s=0, w=1.0, position=3, uniprot="P1"),
            _score(
                "A",
                "a4",
                s=1,
                w=1.5,
                position=4,
                uniprot="P1",
                synonymous_mut=True,
                nonsense_mut=True,
            ),
            _score("A", "a5", s=2, w=1.8, position=7, uniprot=None, wt_mut=True),
            _score(
                "B", "b1", s=-0.5, w=0.5, position=5, uniprot="P2", nonsense_mut=True
            ),
            _score("B", "b2", s=0.4, w=1.4, position=6, uniprot="P2"),
            _score(
                "C", "c1", s=-0.3, w=0.7, position=8, uniprot="P3", nonsense_mut=True
            ),
            _score("D", "d1", s=0.5, w=1.2, position=10, uniprot="P4"),
        ]
    )
    params = pd.DataFrame(
        [
            {"score_urn": "A", "sigma_neut": 2.0, "median": 0.0, "mad": 2.0},
            {"score_urn": "B", "sigma_neut": 0.0, "median": 0.0, "mad": 0.0},
            {"score_urn": "C", "sigma_neut": 1.0, "median": 0.0, "mad": 1.0},
            {"score_urn": "D", "sigma_neut": 1.0, "median": 0.0, "mad": 1.0},
        ]
    )
    meta = pd.DataFrame(
        [
            {"score_urn": "A", "taxid": 9606},
            {"score_urn": "B", "taxid": 9606},
            {"score_urn": "C", "taxid": 10090},
            {"score_urn": "D", "taxid": 9606},
        ]
    )
    clinvar = pd.DataFrame(
        [
            {
                "identifier_uniprot": "P1",
                "position": 1,
                "wt": "A",
                "mut": "V",
                "clnsig": "pathogenic",
            },
            {
                "identifier_uniprot": "P1",
                "position": 1,
                "wt": "A",
                "mut": "V",
                "clnsig": "conflicting classifications of pathogenicity",
            },
            {
                "identifier_uniprot": "P1",
                "position": 2,
                "wt": "A",
                "mut": "V",
                "clnsig": "likely benign",
            },
            {
                "identifier_uniprot": "P1",
                "position": 3,
                "wt": "A",
                "mut": "V",
                "clnsig": "uncertain significance",
            },
            {
                "identifier_uniprot": "P2",
                "position": 5,
                "wt": "A",
                "mut": "V",
                "clnsig": "benign",
            },
            {
                "identifier_uniprot": None,
                "position": 7,
                "wt": "A",
                "mut": "V",
                "clnsig": "pathogenic",
            },
        ]
    )
    gwas = pd.DataFrame(
        [
            {
                "identifier_uniprot": "P1",
                "position": 1,
                "wt": "A",
                "mut": "V",
                "study_id": "G1",
                "beta": 0.5,
                "pvalue_mantissa": 2.0,
                "pvalue_exponent": -8,
            },
            {
                "identifier_uniprot": "P1",
                "position": 1,
                "wt": "A",
                "mut": "V",
                "study_id": "G1b",
                "beta": -0.2,
                "pvalue_mantissa": 1.0,
                "pvalue_exponent": -6,
            },
            {
                "identifier_uniprot": "P2",
                "position": 5,
                "wt": "A",
                "mut": "V",
                "study_id": "G2",
                "beta": 0.1,
                "pvalue_mantissa": 3.0,
                "pvalue_exponent": -9,
            },
            {
                "identifier_uniprot": None,
                "position": 7,
                "wt": "A",
                "mut": "V",
                "study_id": "G3",
                "beta": 0.3,
                "pvalue_mantissa": 4.0,
                "pvalue_exponent": -5,
            },
        ]
    )
    return scores, params, meta, clinvar, gwas


def test_transforms_flags_and_variant_matches_preserve_source_rows() -> None:
    scores, params, meta, clinvar, gwas = _inputs()
    result = evaluate_validation(
        scores=scores, params=params, meta=meta, clinvar=clinvar, gwas=gwas
    )

    assert list(result) == [
        "scores",
        "controls",
        "clinvar_matches",
        "gwas_matches",
        "ctrl_roc",
        "clinvar_roc",
        "gwas_roc",
        "auc_summary",
        "counts",
    ]
    transformed = result["scores"].set_index("source_row")
    assert transformed.loc["a1", "ns"] == -1.0
    assert transformed.loc["a1", "aw"] == pytest.approx(0.8)
    assert transformed.loc["a1", "p"] == pytest.approx(0.1)
    assert transformed.loc["a1", "ap"] == pytest.approx(0.4)
    assert np.isinf(transformed.loc["b1", "p"])
    assert np.isneginf(transformed.loc["b1", "ns"])

    control_labels = result["controls"].set_index("source_row")["cat"]
    assert bool(control_labels.loc["a1"])
    assert not bool(control_labels.loc["a2"])
    assert not bool(control_labels.loc["a4"])
    assert "a3" not in control_labels.index

    clinvar_matches = result["clinvar_matches"]
    assert len(clinvar_matches) == 5
    a1_labels = clinvar_matches.loc[clinvar_matches["source_row"].eq("a1")]
    assert a1_labels["cat"].tolist()[0] is True
    assert a1_labels["cat"].isna().sum() == 1
    assert (
        clinvar_matches.loc[clinvar_matches["source_row"].eq("a3"), "cat"].isna().all()
    )
    assert "a5" not in set(clinvar_matches["source_row"])

    gwas_matches = result["gwas_matches"]
    assert len(gwas_matches) == 8
    assert gwas_matches["gwas_hit"].sum() == 3
    assert set(gwas_matches.loc[gwas_matches["source_row"].eq("a1"), "study_id"]) == {
        "G1",
        "G1b",
    }
    assert not gwas_matches.loc[gwas_matches["source_row"].eq("d1"), "gwas_hit"].any()
    assert "c1" not in set(gwas_matches["source_row"])
    assert "a5" not in set(gwas_matches["source_row"])

    gwas_counts = result["counts"].loc[result["counts"]["benchmark"].eq("gwas")]
    assert set(gwas_counts["score_urn"]) == {"all", "A", "B"}
    pooled = gwas_counts.loc[gwas_counts["score_urn"].eq("all")].iloc[0]
    assert pooled["n_observations"] == 7
    assert pooled["n_positive"] == 3
    assert pooled["n_negative"] == 4


def test_control_roc_matches_r_left_step_oracle() -> None:
    scores = pd.DataFrame(
        [
            _score(
                "study",
                "positive-1",
                s=-2,
                w=0.2,
                position=1,
                uniprot="P",
                nonsense_mut=True,
            ),
            _score(
                "study", "negative", s=-1, w=0.8, position=2, uniprot="P", wt_mut=True
            ),
            _score(
                "study",
                "positive-2",
                s=0,
                w=1.2,
                position=3,
                uniprot="P",
                nonsense_mut=True,
            ),
        ]
    )
    params = pd.DataFrame(
        [{"score_urn": "study", "sigma_neut": 1.0, "median": 0.0, "mad": 1.0}]
    )
    meta = pd.DataFrame([{"score_urn": "study", "taxid": 9606}])
    result = evaluate_validation(
        scores=scores,
        params=params,
        meta=meta,
        clinvar=pd.DataFrame(),
        gwas=pd.DataFrame(),
    )

    curve = result["ctrl_roc"].loc[
        result["ctrl_roc"]["score_type"].eq("s")
        & result["ctrl_roc"]["score_urn"].eq("all")
    ]
    assert curve["thresh"].tolist() == [-np.inf, -2.0, -1.0, 0.0, np.inf]
    assert curve["tp"].tolist() == [0, 1, 1, 2, 2]
    assert curve["fp"].tolist() == [0, 0, 1, 1, 1]
    assert curve["auc"].iloc[0] == pytest.approx(0.5)
    summary = (
        result["auc_summary"]
        .loc[
            result["auc_summary"]["benchmark"].eq("controls")
            & result["auc_summary"]["score_type"].eq("s")
            & result["auc_summary"]["score_urn"].eq("all")
        ]
        .iloc[0]
    )
    assert summary["pr_auc"] == pytest.approx(0.75)


def test_one_class_and_empty_inputs_have_defined_outputs() -> None:
    one_class_scores = pd.DataFrame(
        [_score("only", "x", s=0, w=0.8, position=1, uniprot="P", nonsense_mut=True)]
    )
    params = pd.DataFrame(
        [{"score_urn": "only", "sigma_neut": 1.0, "median": 0.0, "mad": 1.0}]
    )
    meta = pd.DataFrame([{"score_urn": "only", "taxid": 9606}])
    one_class = evaluate_validation(
        scores=one_class_scores,
        params=params,
        meta=meta,
        clinvar=pd.DataFrame(),
        gwas=pd.DataFrame(),
    )
    summary = (
        one_class["auc_summary"]
        .loc[
            one_class["auc_summary"]["benchmark"].eq("controls")
            & one_class["auc_summary"]["score_type"].eq("s")
            & one_class["auc_summary"]["score_urn"].eq("all")
        ]
        .iloc[0]
    )
    assert np.isnan(summary["auc"])
    assert summary["pr_auc"] == pytest.approx(1.0)

    empty = evaluate_validation(
        scores=pd.DataFrame(),
        params=pd.DataFrame(),
        meta=pd.DataFrame(),
        clinvar=pd.DataFrame(),
        gwas=pd.DataFrame(),
    )
    assert list(empty) == list(one_class)
    assert empty["scores"].empty
    assert empty["clinvar_matches"].empty
    assert empty["gwas_matches"].empty
    assert empty["ctrl_roc"].columns.tolist() == one_class["ctrl_roc"].columns.tolist()
    assert (
        empty["auc_summary"].columns.tolist()
        == one_class["auc_summary"].columns.tolist()
    )
    assert empty["counts"].columns.tolist() == one_class["counts"].columns.tolist()
