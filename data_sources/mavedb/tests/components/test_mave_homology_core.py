"""Core checks for the Python port of the MAVE homology correlations."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from data_sources.mavedb.analysis._mave_homology import (
    HOMOLOGY_KEY_COLUMNS,
    build_homology_key,
    calculate_correlations,
    correlation_stats,
    _p_adjust_fdr,
)


def _metadata(
    urn: str,
    *,
    uniprot: str | None,
    name: str | None,
    organism: str = "Homo sapiens",
    study: str | None = None,
    experiment: str | None = None,
    meta_study: bool = False,
) -> dict[str, object]:
    return {
        "score_urn": urn,
        "experiment_set_urn": study or f"set:{urn}",
        "experiment_urn": experiment or f"exp:{urn}",
        "organism": organism,
        "target_name": name,
        "identifier_uniprot": uniprot,
        "meta_study": meta_study,
    }


def _params(*urns: str) -> pd.DataFrame:
    return pd.DataFrame({"score_urn": urns, "sigma_neut": [0.1] * len(urns)})


def _homology_row(
    *,
    target_id: str = "ENSG1.2",
    source_id: str = "ENSG2.3",
    target_align_seq: str = "A-CD",
    source_align_seq: str = "AT-D",
    relationship: str = "ortholog_one2one",
) -> dict[str, object]:
    return {
        "taxonomy_level": "species",
        "target_species": "homo_sapiens",
        "source_species": "mus_musculus",
        "type": relationship,
        "target_id": target_id,
        "source_id": source_id,
        "target_align_seq": target_align_seq,
        "source_align_seq": source_align_seq,
        "target_perc_pos": 75.0,
        "target_perc_id": 50.0,
    }


def test_build_homology_key_maps_alignment_gaps_to_residue_coordinates() -> None:
    homology = pd.DataFrame([_homology_row()])
    ids = pd.DataFrame({"From": ["P1", "P2"], "To": ["ENSG1.9", "ENSG2"]})

    key = build_homology_key(homology, ids)

    assert key["type"].tolist() == ["ortholog_one2one"] * 4
    assert key["target_wt"].tolist() == list("A-CD")
    assert key["source_wt"].tolist() == list("AT-D")
    assert key["target_position"].iloc[[0, 2, 3]].tolist() == [1, 2, 3]
    assert pd.isna(key["target_position"].iloc[1])
    assert key["source_position"].iloc[[0, 1, 3]].tolist() == [1, 2, 3]
    assert pd.isna(key["source_position"].iloc[2])
    assert key.loc[0, "target_id"] == "ENSG1"
    assert key.loc[0, "target_uniprot"] == "P1"
    assert key.loc[0, "source_uniprot"] == "P2"


def test_build_homology_key_rejects_unequal_alignments_and_accepts_normalized_ids() -> (
    None
):
    ids = pd.DataFrame({"uniprot_id": ["P1", "P2"], "ensembl_id": ["ENSG1", "ENSG2"]})

    with pytest.raises(ValueError, match="equal lengths"):
        build_homology_key(
            pd.DataFrame([_homology_row(target_align_seq="AC", source_align_seq="A")]),
            ids,
        )


def test_correlation_stats_match_base_r_and_bh_fdr() -> None:
    w1 = np.array([0.3, 0.3, 1.0, 1.4, 1.4, 0.8])
    w2 = np.array([0.2, 0.7, 0.9, 1.1, 1.8, 1.2])
    mode1 = ["ko", "del", "neut", "pos", "pos", "neut"]
    mode2 = ["ko", "neut", "neut", "pos", "noise", "del"]

    result = correlation_stats(w1, w2, mode1, mode2)

    assert result["shared_variants"] == 6
    assert result["pearson"] == pytest.approx(0.8111968, abs=1e-7)
    assert result["pearson_low"] == pytest.approx(-0.001066674, abs=1e-7)
    assert result["pearson_high"] == pytest.approx(0.9785461, abs=1e-7)
    assert result["pearson_p"] == pytest.approx(0.05010485, abs=1e-8)
    assert result["spearman"] == pytest.approx(0.7650369, abs=1e-7)
    assert result["spearman_p"] == pytest.approx(0.07632564, abs=1e-8)
    assert result["cohens_kappa"] == pytest.approx(0.3571429, abs=1e-7)
    assert _p_adjust_fdr(
        [result["pearson_p"], 0.03, result["spearman_p"], 0.9]
    ) == pytest.approx(
        [0.1002097085060923, 0.1002097085060923, 0.1017675146376640, 0.9]
    )


def test_three_variant_pearson_interval_is_missing_like_r() -> None:
    result = correlation_stats(
        [1, 2, 3], [3, 1, 2], ["ko", "del", "neut"], ["ko", "neut", "del"]
    )

    assert np.isnan(result["pearson_low"])
    assert np.isnan(result["pearson_high"])


def test_same_gene_pairs_average_duplicate_hgvs_and_exclude_meta_and_missing_keys() -> (
    None
):
    meta = pd.DataFrame(
        [
            _metadata("urn:a", uniprot="P1", name="GENE", study="set:shared"),
            _metadata("urn:b", uniprot="P1", name="GENE", study="set:shared"),
            _metadata("urn:c", uniprot=None, name="Fallback"),
            _metadata("urn:d", uniprot=None, name="Fallback"),
            _metadata("urn:e", uniprot=None, name=None),
            _metadata("urn:f", uniprot=None, name=None),
            _metadata("urn:meta", uniprot="P1", name="GENE", meta_study=True),
        ]
    )
    scores = pd.DataFrame(
        [
            ("urn:a", "p.A1V", 0.8),
            ("urn:a", "p.A1V", 1.2),
            ("urn:a", "p.C2V", 1.4),
            ("urn:a", "p.D3V", 1.8),
            ("urn:a", "p.E4V", 0.6),
            ("urn:b", "p.A1V", 0.8),
            ("urn:b", "p.C2V", 1.2),
            ("urn:b", "p.D3V", 1.6),
            ("urn:b", "p.E4V", 0.4),
            ("urn:c", "p.A1V", 0.7),
            ("urn:c", "p.C2V", 1.0),
            ("urn:c", "p.D3V", 1.3),
            ("urn:d", "p.A1V", 0.8),
            ("urn:d", "p.C2V", 1.1),
            ("urn:d", "p.D3V", 1.4),
            ("urn:e", "p.A1V", 0.7),
            ("urn:e", "p.C2V", 1.0),
            ("urn:e", "p.D3V", 1.3),
            ("urn:f", "p.A1V", 0.8),
            ("urn:f", "p.C2V", 1.1),
            ("urn:f", "p.D3V", 1.4),
            ("urn:meta", "p.A1V", 0.7),
            ("urn:meta", "p.C2V", 1.0),
            ("urn:meta", "p.D3V", 1.3),
        ],
        columns=["score_urn", "hgvs_pro", "w"],
    )
    singles = pd.DataFrame(columns=["score_urn", "position", "wt", "mut", "w"])
    homology_key = pd.DataFrame(columns=HOMOLOGY_KEY_COLUMNS)

    result = calculate_correlations(
        meta, scores, singles, _params(*meta.score_urn), homology_key
    )

    pairs = set(zip(result["score_urn1"], result["score_urn2"]))
    assert pairs == {
        ("urn:a", "urn:b"),
        ("urn:b", "urn:a"),
        ("urn:c", "urn:d"),
        ("urn:d", "urn:c"),
    }
    assert not (result["score_urn1"] == result["score_urn2"]).any()
    assert "urn:meta" not in set(result["score_urn1"]) | set(result["score_urn2"])
    ab = result.loc[
        result["score_urn1"].eq("urn:a") & result["score_urn2"].eq("urn:b")
    ].iloc[0]
    assert ab["shared_variants"] == 4
    assert ab["pearson"] == pytest.approx(
        np.corrcoef([1.0, 1.4, 1.8, 0.6], [0.8, 1.2, 1.6, 0.4])[0, 1]
    )
    assert ab["species1"] == "homo_sapiens"


def test_name_fallback_matches_known_id_only_from_missing_id_direction() -> None:
    meta = pd.DataFrame(
        [
            _metadata("urn:no-id", uniprot=None, name="GENE"),
            _metadata("urn:with-id", uniprot="P1", name="GENE"),
        ]
    )
    scores = pd.DataFrame(
        [
            (urn, hgvs, value)
            for urn, values in (
                ("urn:no-id", [0.5, 1.0, 1.5]),
                ("urn:with-id", [0.6, 1.1, 1.4]),
            )
            for hgvs, value in zip(("p.A1V", "p.C2V", "p.D3V"), values)
        ],
        columns=["score_urn", "hgvs_pro", "w"],
    )
    singles = pd.DataFrame(columns=["score_urn", "position", "wt", "mut", "w"])
    homology_key = pd.DataFrame(columns=HOMOLOGY_KEY_COLUMNS)

    result = calculate_correlations(
        meta, scores, singles, _params(*meta.score_urn), homology_key
    )

    assert list(zip(result["score_urn1"], result["score_urn2"])) == [
        ("urn:no-id", "urn:with-id")
    ]


def test_homolog_matches_require_same_alternate_amino_acid() -> None:
    meta = pd.DataFrame(
        [
            _metadata("urn:target", uniprot="P1", name="TARGET"),
            _metadata(
                "urn:source", uniprot="P2", name="SOURCE", organism="Mus musculus"
            ),
        ]
    )
    scores = pd.DataFrame(
        [
            ("urn:target", "p.A1V", 0.2),
            ("urn:target", "p.C2V", 0.8),
            ("urn:target", "p.D3V", 1.4),
            ("urn:target", "p.E4V", 1.8),
            ("urn:source", "p.A1V", 0.3),
            ("urn:source", "p.C2V", 0.9),
            ("urn:source", "p.D3V", 1.3),
            ("urn:source", "p.E4V", 1.7),
        ],
        columns=["score_urn", "hgvs_pro", "w"],
    )
    singles = pd.DataFrame(
        [
            ("urn:target", position, wt, mut, value)
            for position, wt, mut, value in zip(
                (1, 2, 3, 4), "ACDE", ("V", "W", "V", "V"), (0.2, 0.8, 1.4, 1.8)
            )
        ]
        + [
            ("urn:source", position, wt, "V", value)
            for position, wt, value in zip((1, 2, 3, 4), "ACDE", (0.3, 0.9, 1.3, 1.7))
        ],
        columns=["score_urn", "position", "wt", "mut", "w"],
    )
    homology = pd.DataFrame(
        [
            {
                **_homology_row(
                    target_align_seq="ACDE",
                    source_align_seq="ACDE",
                ),
                "target_id": "ENSG1",
                "source_id": "ENSG2",
                "target_perc_pos": 80.0,
                "target_perc_id": 60.0,
            }
        ]
    )
    homology_key = build_homology_key(
        homology,
        pd.DataFrame({"uniprot_id": ["P1", "P2"], "ensembl_id": ["ENSG1", "ENSG2"]}),
    )

    result = calculate_correlations(
        meta, scores, singles, _params(*meta.score_urn), homology_key
    )

    assert len(result) == 1
    row = result.iloc[0]
    assert (row["score_urn1"], row["score_urn2"]) == ("urn:source", "urn:target")
    assert row["gene_relationship"] == "Ortholog (one to one)"
    assert row["percent_identity"] == 60.0
    assert row["percent_positions"] == 80.0
    assert row["shared_variants"] == 3
    assert np.isnan(row["pearson_low"])
    assert np.isnan(row["pearson_high"])
