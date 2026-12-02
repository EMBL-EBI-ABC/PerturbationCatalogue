"""Focused tests for the ClinVar homology analysis port."""

import numpy as np
import pandas as pd
import pytest

from data_sources.mavedb.analysis._homology_clinvar import (
    calc_roc,
    combine_clnsigs,
    evaluate_clinvar,
    pr_auc,
)


@pytest.mark.parametrize(
    ("labels", "expected"),
    [
        ([], "uncertain significance"),
        (["other", "uncertain significance"], "uncertain significance"),
        (["likely benign", "benign"], "benign"),
        (["likely pathogenic", "pathogenic"], "pathogenic"),
        (
            ["likely pathogenic", "benign"],
            "conflicting classifications of pathogenicity",
        ),
        (
            ["pathogenic", "conflicting classifications of pathogenicity"],
            "conflicting classifications of pathogenicity",
        ),
    ],
)
def test_combine_clnsigs_uses_source_precedence(labels, expected):
    assert combine_clnsigs(labels) == expected


def test_calc_roc_matches_base_r_for_tied_thresholds_and_step_areas():
    # Base-R oracle: thresholds -Inf, 0.1, 0.2, 0.8, Inf; left-step AUC 0.75,
    # and the source pr_auc helper returns 1.0 for this curve.
    curve = calc_roc(
        [True, False, True, False],
        [0.1, 0.2, 0.2, 0.8],
        greater=False,
    )

    assert curve["thresh"].tolist() == [-np.inf, 0.1, 0.2, 0.8, np.inf]
    assert curve[["tp", "tn", "fp", "fn"]].values.tolist() == [
        [0, 2, 0, 2],
        [1, 2, 0, 1],
        [2, 1, 1, 0],
        [2, 0, 2, 0],
        [2, 0, 2, 0],
    ]
    assert curve["auc"].tolist() == pytest.approx([0.75] * 5)
    assert pr_auc(curve["tpr"], curve["precision"]) == pytest.approx(1.0)


def test_calc_roc_returns_stable_empty_and_one_class_results():
    empty = calc_roc([], [])
    assert empty.empty
    assert empty.columns.tolist() == [
        "thresh",
        "tp",
        "tn",
        "fp",
        "fn",
        "tpr",
        "tnr",
        "fpr",
        "precision",
        "auc",
    ]
    assert np.isnan(pr_auc([], []))

    one_class = calc_roc([True, True], [0.1, 0.2], greater=True)
    assert len(one_class) == 4
    assert one_class["auc"].isna().all()
    assert one_class["fpr"].isna().all()


def _fixture_inputs():
    clinvar = pd.DataFrame(
        [
            ("P_TARGET", "pathogenic", 1, "A", "V"),
            ("P_TARGET", "likely pathogenic", 1, "A", "V"),
            ("P_TARGET", "benign", 2, "C", "V"),
            (
                "P_TARGET",
                "conflicting classifications of pathogenicity",
                3,
                "D",
                "A",
            ),
            ("P_TARGET", "pathogenic", 4, "X", "V"),
        ],
        columns=[
            "uniprotAccessions",
            "clinicalSignificances",
            "aminoAcidPosition",
            "referenceAminoAcid",
            "alternateAminoAcid",
        ],
    )
    scores = pd.DataFrame(
        [
            ("urn:test", "P_HOMOLOG", 0.1, 10, "G", "V"),
            ("urn:test", "P_HOMOLOG", 1.2, 11, "C", "V"),
            ("urn:test", "P_HOMOLOG", 0.8, 12, "D", "A"),
        ],
        columns=["score_urn", "identifier_uniprot", "w", "position", "wt", "mut"],
    )
    params = pd.DataFrame([("urn:test", 1.0)], columns=["score_urn", "sigma_neut"])
    homology_key = pd.DataFrame(
        [
            (
                "human",
                "mouse",
                "ortholog_one2one",
                "ENSG_TARGET",
                "P_TARGET",
                "ENSG_HOMOLOG",
                "P_HOMOLOG",
                1,
                10,
                "A",
                "G",
                0.9,
                0.7,
            ),
            (
                "human",
                "mouse",
                "ortholog_one2one",
                "ENSG_TARGET",
                "P_TARGET",
                "ENSG_HOMOLOG",
                "P_HOMOLOG",
                2,
                11,
                "C",
                "C",
                0.9,
                0.7,
            ),
            (
                "human",
                "mouse",
                "ortholog_one2one",
                "ENSG_TARGET",
                "P_TARGET",
                "ENSG_HOMOLOG",
                "P_HOMOLOG",
                3,
                12,
                "D",
                "D",
                0.9,
                0.7,
            ),
        ],
        columns=[
            "target_species",
            "source_species",
            "type",
            "target_id",
            "target_uniprot",
            "source_id",
            "source_uniprot",
            "target_position",
            "source_position",
            "target_wt",
            "source_wt",
            "target_perc_pos",
            "target_perc_id",
        ],
    )
    return clinvar, scores, params, homology_key


def test_evaluate_clinvar_consolidates_and_maps_target_and_homolog_residues():
    tables = evaluate_clinvar(*_fixture_inputs())

    assert list(tables) == [
        "combined_clinvar",
        "clinvar_homologs",
        "clinvar_counts",
        "clinvar_roc",
        "clinvar_summary",
    ]
    combined = tables["combined_clinvar"]
    assert len(combined) == 3
    assert combined["clnsig"].tolist() == [
        "pathogenic",
        "benign",
        "conflicting classifications of pathogenicity",
    ]

    homologs = tables["clinvar_homologs"]
    assert len(homologs) == 3
    assert homologs["position"].tolist() == [1, 2, 3]
    assert homologs["homolog_position"].tolist() == [10, 11, 12]
    assert homologs["same_wt"].tolist() == ["Diff. WT", "Same WT", "Same WT"]
    assert homologs["homolog_wt"].tolist() == ["G", "C", "D"]
    assert homologs["target_perc_id"].tolist() == [0.7, 0.7, 0.7]


def test_evaluate_clinvar_preserves_count_scope_and_score_orientations():
    tables = evaluate_clinvar(*_fixture_inputs())
    counts = tables["clinvar_counts"].set_index(["type", "same_wt"])
    assert counts.loc[("All", "Both"), "n_variants"] == 3
    assert counts.loc[("All", "Both"), "n_studies"] == 1
    assert counts.loc[("All", "Same WT"), "n_variants"] == 2
    assert counts.loc[("All", "Diff. WT"), "n_variants"] == 1

    roc = tables["clinvar_roc"]
    overall = roc.loc[
        roc["score_type"].eq("p")
        & roc["type"].eq("All")
        & roc["same_wt"].eq("Both")
        & roc["homolog_urn"].eq("All")
    ]
    assert overall["auc"].tolist() == pytest.approx([1.0] * len(overall))
    assert overall["pr_auc"].tolist() == pytest.approx([1.0] * len(overall))
    assert overall["n_variants"].eq(3).all()
    assert set(roc["score_type"]) == {"w", "aw", "p", "ap"}

    one_class = roc.loc[
        roc["score_type"].eq("p")
        & roc["type"].eq("Ortholog (one to one)")
        & roc["same_wt"].eq("Diff. WT")
        & roc["homolog_urn"].eq("urn:test")
    ]
    assert not one_class.empty
    assert one_class["auc"].isna().all()

    summary = tables["clinvar_summary"]
    total = summary.loc[summary["type"].eq("All") & summary["same_wt"].eq("Both")].iloc[
        0
    ]
    assert total["auc"] == pytest.approx(1.0)
    assert total["n_variants"] == 3


def test_evaluate_clinvar_returns_schema_stable_empty_tables():
    clinvar, scores, params, homology_key = _fixture_inputs()
    tables = evaluate_clinvar(
        clinvar.iloc[0:0],
        scores.iloc[0:0],
        params,
        homology_key.iloc[0:0],
    )

    assert all(table.empty for table in tables.values())
    assert tables["combined_clinvar"].columns.tolist() == [
        "identifier_uniprot",
        "position",
        "wt",
        "mut",
        "clnsig",
    ]
    assert "auc" in tables["clinvar_roc"].columns
    assert tables["clinvar_summary"].columns.tolist() == [
        "type",
        "same_wt",
        "auc",
        "pr_auc",
        "n_variants",
        "n_studies",
    ]


def test_evaluate_clinvar_does_not_match_missing_join_keys():
    clinvar, scores, params, homology_key = _fixture_inputs()
    clinvar.loc[len(clinvar)] = ("P_TARGET", "benign", 99, "E", "V")
    scores.loc[len(scores)] = ("urn:missing", None, 0.5, None, None, "V")

    tables = evaluate_clinvar(clinvar, scores, params, homology_key)

    assert len(tables["combined_clinvar"]) == 4
    assert len(tables["clinvar_homologs"]) == 3
