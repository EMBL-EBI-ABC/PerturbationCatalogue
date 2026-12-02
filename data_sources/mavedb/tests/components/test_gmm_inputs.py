"""Chunked input validation, selection, and staging tests for MaveDB GMMs."""

from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

MODULE_PATH = Path(__file__).resolve().parents[2] / "analysis" / "_gmm_inputs.py"
MODULE_SPEC = importlib.util.spec_from_file_location("mavedb_gmm_inputs", MODULE_PATH)
gmm_inputs = importlib.util.module_from_spec(MODULE_SPEC)
sys.modules[MODULE_SPEC.name] = gmm_inputs
MODULE_SPEC.loader.exec_module(gmm_inputs)

InputDataError = gmm_inputs.InputDataError
prepare_inputs = gmm_inputs.prepare_inputs

CATALOGUE_SCORE_COLUMNS = [
    "dataset_id",
    "source_row",
    "hgvs_nt",
    "hgvs_pro",
    "score",
]
CATALOGUE_META_COLUMNS = [
    "dataset_id",
    "meta_study",
    "analysis_types",
    "target_name",
    "target_category",
    "taxid",
]
LEGACY_SCORE_COLUMNS = ["score_urn", "hgvs_nt", "hgvs_pro", "score"]
LEGACY_META_COLUMNS = ["score_urn", "meta_study"]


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


def _catalogue_meta(study_id: str, **overrides: str) -> dict[str, str]:
    row = {
        "dataset_id": study_id,
        "meta_study": "FALSE",
        "analysis_types": '["maves"]',
        "target_name": "GENE",
        "target_category": "protein_coding",
        "taxid": "9606",
    }
    row.update(overrides)
    return row


def _catalogue_score(
    study_id: str,
    source_row: str,
    score: str,
    hgvs_pro: str = "p.Ala1Val",
    hgvs_nt: str = "NA",
) -> dict[str, str]:
    return {
        "dataset_id": study_id,
        "source_row": source_row,
        "hgvs_nt": hgvs_nt,
        "hgvs_pro": hgvs_pro,
        "score": score,
    }


def _prepare_catalogue(
    tmp_path: Path,
    score_rows: list[dict[str, str]],
    metadata_rows: list[dict[str, str]],
    **options: Any,
):
    scores_path = tmp_path / "scores.tsv"
    metadata_path = tmp_path / "metadata.tsv"
    _write_table(scores_path, CATALOGUE_SCORE_COLUMNS, score_rows)
    _write_table(metadata_path, CATALOGUE_META_COLUMNS, metadata_rows)
    return prepare_inputs(scores_path, metadata_path, **options)


def test_chunked_reservoir_is_reproducible_and_qc_separates_invalid_from_subset(
    tmp_path: Path,
) -> None:
    scores = [
        _catalogue_score("study-a", "1", "1.0", hgvs_pro="p.="),
        _catalogue_score("study-a", "2", "2.0"),
        _catalogue_score("study-a", "3", "NA"),
        _catalogue_score("study-a", "4", "invalid"),
        _catalogue_score("study-a", "5", "inf"),
        _catalogue_score("study-a", "6", "3.0", hgvs_pro="NA"),
        _catalogue_score("study-a", "7", "4.0", hgvs_pro="p.[Ala1Val;Gly2Asp]"),
        _catalogue_score("study-a", "8", "5.0", hgvs_pro="p.Ala1Val"),
    ]
    metadata = [_catalogue_meta("study-a")]

    with _prepare_catalogue(
        tmp_path,
        scores,
        metadata,
        study_ids=("study-a",),
        max_study_rows=2,
        seed=17,
        chunk_size=2,
    ) as prepared:
        assert prepared.study_counts == {"study-a": 4}
        qc = prepared.study_qc["study-a"]
        assert qc["raw_rows"] == 8
        assert qc["eligible_rows"] == 4
        assert qc["selected_rows"] == 2
        assert qc["invalid_rows"] == 4
        assert qc["subset_excluded_rows"] == 2
        assert qc["excluded_rows"] == 6
        assert qc["missing_score_rows"] == 1
        assert qc["invalid_score_rows"] == 1
        assert qc["nonfinite_score_rows"] == 1
        assert qc["missing_hgvs_pro_rows"] == 1
        assert qc["selected_text_bytes"] > 0
        assert qc["staged_bytes_estimate"] >= qc["selected_text_bytes"]
        first_rows = next(prepared.iter_studies(("study-a",)))[1]
        first_selection = first_rows["source_row"].tolist()
        assert first_selection == sorted(first_selection, key=int)
        assert list(first_rows.columns) == [
            "dataset_id",
            "source_row",
            "hgvs_nt",
            "hgvs_pro",
            "score",
            "score_urn",
        ]
        excluded = pd.read_csv(
            prepared.exclusions_path, sep="\t", keep_default_na=False
        )
        assert excluded["reason"].value_counts().to_dict() == {
            "study_row_cap": 2,
            "missing_score": 1,
            "invalid_score": 1,
            "nonfinite_score": 1,
            "missing_hgvs_pro": 1,
        }

    with _prepare_catalogue(
        tmp_path,
        scores,
        metadata,
        study_ids=("study-a",),
        max_study_rows=2,
        seed=17,
        chunk_size=3,
    ) as prepared:
        second_selection = next(prepared.iter_studies(("study-a",)))[1][
            "source_row"
        ].tolist()
    assert second_selection == first_selection


def test_literal_na_identifier_and_missing_nucleotide_are_preserved_correctly(
    tmp_path: Path,
) -> None:
    with _prepare_catalogue(
        tmp_path,
        [_catalogue_score("NA", "1", "0.25", hgvs_nt="NA", hgvs_pro="p.=")],
        [_catalogue_meta("NA")],
        study_ids=("NA",),
        chunk_size=1,
    ) as prepared:
        scratch = prepared.exclusions_path.parent
        assert scratch.exists()
        study_id, frame = next(prepared.iter_studies(("NA",)))
        assert study_id == "NA"
        assert frame.at[0, "dataset_id"] == "NA"
        assert frame.at[0, "score_urn"] == "NA"
        assert pd.isna(frame.at[0, "hgvs_nt"])
        assert frame.at[0, "hgvs_pro"] == "p.="
    assert not scratch.exists()


def test_unseeded_reservoir_passes_none_to_random_generator(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    real_random = gmm_inputs.random.Random
    observed_seeds: list[int | None] = []

    def capture_seed(seed: int | None = None):
        observed_seeds.append(seed)
        return real_random(seed)

    monkeypatch.setattr(gmm_inputs.random, "Random", capture_seed)
    with _prepare_catalogue(
        tmp_path,
        [
            _catalogue_score("study-a", "1", "0.5"),
            _catalogue_score("study-a", "2", "1.5"),
        ],
        [_catalogue_meta("study-a")],
        max_study_rows=1,
        seed=None,
    ) as prepared:
        assert prepared.study_counts == {"study-a": 2}
    assert observed_seeds == [None]


def test_catalogue_duplicate_identity_is_detected_across_chunks_even_if_invalid(
    tmp_path: Path,
) -> None:
    scores = [
        _catalogue_score("study-a", "1", "1.0"),
        _catalogue_score("study-a", "2", "2.0"),
        _catalogue_score("study-a", "1", "NA", hgvs_pro="NA"),
    ]
    with pytest.raises(InputDataError, match="duplicate catalogue observation key"):
        _prepare_catalogue(
            tmp_path,
            scores,
            [_catalogue_meta("study-a")],
            chunk_size=1,
        )


def test_catalogue_source_rows_must_have_canonical_integer_spelling(
    tmp_path: Path,
) -> None:
    scores = [
        _catalogue_score("study-a", "1", "1.0"),
        _catalogue_score("study-a", "01", "2.0"),
    ]
    with pytest.raises(InputDataError, match="canonical positive integer"):
        _prepare_catalogue(
            tmp_path,
            scores,
            [_catalogue_meta("study-a")],
            chunk_size=1,
        )


def test_catalogue_metadata_rejections_are_explicit_and_rows_are_keyed(
    tmp_path: Path,
) -> None:
    metadata = [
        _catalogue_meta("human"),
        _catalogue_meta("meta", meta_study="TRUE"),
        _catalogue_meta("not-maves", analysis_types='["mpra"]'),
        _catalogue_meta("missing-category", target_category="NA"),
        _catalogue_meta(
            "multi",
            target_name='["GENE1","GENE2"]',
            target_category='["protein_coding","protein_coding"]',
            taxid="[9606,9606]",
        ),
        _catalogue_meta("nonhuman", taxid="10090"),
        _catalogue_meta("regulatory", target_category="regulatory"),
        _catalogue_meta("ambiguous-meta", meta_study=""),
    ]
    scores = [
        _catalogue_score(study_id, "1", "1.0")
        for study_id in (
            "human",
            "meta",
            "not-maves",
            "missing-category",
            "multi",
            "nonhuman",
            "regulatory",
            "ambiguous-meta",
        )
    ]
    with _prepare_catalogue(tmp_path, scores, metadata, chunk_size=2) as prepared:
        assert prepared.study_counts == {"human": 1}
        eligibility = pd.read_csv(
            prepared.eligibility_path,
            sep="\t",
            keep_default_na=False,
            dtype=str,
        ).set_index("study_id")
        assert eligibility.at["meta", "reason"] == "meta_study"
        assert eligibility.at["not-maves", "reason"] == "not_maves"
        assert eligibility.at["missing-category", "reason"] == "missing_target_category"
        assert eligibility.at["multi", "reason"] == "multi_target"
        assert eligibility.at["nonhuman", "reason"] == "nonhuman_target"
        assert eligibility.at["regulatory", "reason"] == "unsupported_target_category"
        assert eligibility.at["ambiguous-meta", "reason"] == "ambiguous_meta_study"
        exclusions = pd.read_csv(
            prepared.exclusions_path,
            sep="\t",
            keep_default_na=False,
            dtype=str,
        )
        assert set(exclusions["study_id"]) == {
            "meta",
            "not-maves",
            "missing-category",
            "multi",
            "nonhuman",
            "regulatory",
            "ambiguous-meta",
        }
        assert all(exclusions["source_row"] == "1")


def test_metadata_keys_and_unknown_score_joins_are_validated(tmp_path: Path) -> None:
    scores = [_catalogue_score("study-a", "1", "1.0")]
    duplicate_meta = [_catalogue_meta("study-a"), _catalogue_meta("study-a")]
    with pytest.raises(InputDataError, match="duplicate metadata key"):
        _prepare_catalogue(tmp_path, scores, duplicate_meta)

    with pytest.raises(InputDataError, match="no matching metadata record"):
        _prepare_catalogue(
            tmp_path,
            [_catalogue_score("unknown", "1", "1.0")],
            [_catalogue_meta("study-a")],
        )


def test_malformed_metadata_json_is_an_input_error(tmp_path: Path) -> None:
    with pytest.raises(InputDataError, match="analysis_types is malformed JSON"):
        _prepare_catalogue(
            tmp_path,
            [_catalogue_score("study-a", "1", "1.0")],
            [_catalogue_meta("study-a", analysis_types="[maves]")],
        )


def test_max_studies_uses_deterministic_nonempty_eligible_studies(
    tmp_path: Path,
) -> None:
    scores = [
        _catalogue_score("study-b", "1", "1.0"),
        _catalogue_score("study-empty", "1", "NA"),
        _catalogue_score("study-a", "1", "2.0"),
    ]
    metadata = [
        _catalogue_meta("study-b"),
        _catalogue_meta("study-empty"),
        _catalogue_meta("study-a"),
    ]
    with _prepare_catalogue(
        tmp_path, scores, metadata, max_studies=1, chunk_size=1
    ) as prepared:
        assert prepared.study_counts == {"study-a": 1}
        assert [study_id for study_id, _ in prepared.iter_studies(("study-a",))] == [
            "study-a"
        ]
        exclusions = pd.read_csv(
            prepared.exclusions_path, sep="\t", keep_default_na=False
        )
        assert exclusions.loc[exclusions.study_id == "study-b", "reason"].tolist() == [
            "study_limit"
        ]


def test_row_selection_seed_is_stable_when_other_studies_are_requested(
    tmp_path: Path,
) -> None:
    metadata = [_catalogue_meta("study-a"), _catalogue_meta("study-b")]
    scores = []
    for source_row in range(1, 21):
        study_id = "study-a" if source_row % 2 else "study-b"
        scores.append(
            _catalogue_score(study_id, str(source_row // 2 + 1), str(source_row))
        )

    with _prepare_catalogue(
        tmp_path,
        scores,
        metadata,
        study_ids=("study-a",),
        max_study_rows=3,
        seed=99,
        chunk_size=3,
    ) as prepared:
        first = next(prepared.iter_studies(("study-a",)))[1]["source_row"].tolist()

    with _prepare_catalogue(
        tmp_path,
        scores,
        metadata,
        study_ids=("study-b", "study-a"),
        max_study_rows=3,
        seed=99,
        chunk_size=4,
    ) as prepared:
        second = next(prepared.iter_studies(("study-a",)))[1]["source_row"].tolist()
    assert second == first


def test_stage_selector_receives_full_counts_and_stages_only_its_subset(
    tmp_path: Path,
) -> None:
    scores = [
        _catalogue_score("study-a", "1", "1.0"),
        _catalogue_score("study-a", "2", "2.0"),
        _catalogue_score("study-b", "1", "3.0"),
    ]
    observed_counts: dict[str, int] = {}

    def select_only_b(counts: dict[str, int]) -> tuple[str, ...]:
        observed_counts.update(counts)
        return ("study-b",)

    with _prepare_catalogue(
        tmp_path,
        scores,
        [_catalogue_meta("study-a"), _catalogue_meta("study-b")],
        stage_selector=select_only_b,
        chunk_size=1,
    ) as prepared:
        assert observed_counts == {"study-a": 2, "study-b": 1}
        assert prepared.study_counts == observed_counts
        assert prepared.study_qc.keys() == {"study-b"}
        assert [study_id for study_id, _ in prepared.iter_studies(("study-b",))] == [
            "study-b"
        ]
        with pytest.raises(InputDataError, match="was not staged"):
            list(prepared.iter_studies(("study-a",)))


def test_counts_only_returns_full_counts_without_staging_rows(tmp_path: Path) -> None:
    with _prepare_catalogue(
        tmp_path,
        [
            _catalogue_score("study-a", "1", "1.0"),
            _catalogue_score("study-b", "1", "2.0"),
        ],
        [_catalogue_meta("study-a"), _catalogue_meta("study-b")],
        counts_only=True,
        chunk_size=1,
    ) as prepared:
        assert prepared.study_counts == {"study-a": 1, "study-b": 1}
        assert prepared.study_qc == {}
        with pytest.raises(InputDataError, match="was not staged"):
            list(prepared.iter_studies(("study-a",)))


def test_legacy_adapter_preserves_duplicate_observations_and_original_columns(
    tmp_path: Path,
) -> None:
    scores_path = tmp_path / "legacy-scores.tsv"
    metadata_path = tmp_path / "legacy-meta.tsv"
    duplicate = {
        "score_urn": "NA",
        "hgvs_nt": "NA",
        "hgvs_pro": "p.Ala1Val",
        "score": "0.5",
    }
    _write_table(scores_path, LEGACY_SCORE_COLUMNS, [duplicate, duplicate.copy()])
    _write_table(
        metadata_path,
        LEGACY_META_COLUMNS,
        [{"score_urn": "NA", "meta_study": "FALSE"}],
    )
    with prepare_inputs(
        scores_path,
        metadata_path,
        input_format="legacy",
        study_ids=("NA",),
        chunk_size=1,
    ) as prepared:
        assert prepared.study_counts == {"NA": 2}
        frame = next(prepared.iter_studies(("NA",)))[1]
        assert len(frame) == 2
        assert list(frame.columns) == ["score_urn", "hgvs_nt", "hgvs_pro", "score"]
        assert frame["score_urn"].tolist() == ["NA", "NA"]
        assert frame["score"].tolist() == [0.5, 0.5]


def test_explicit_ineligible_or_absent_study_fails_clearly(tmp_path: Path) -> None:
    with pytest.raises(InputDataError, match="metadata-ineligible"):
        _prepare_catalogue(
            tmp_path,
            [_catalogue_score("study-a", "1", "1.0")],
            [_catalogue_meta("study-a", meta_study="TRUE")],
            study_ids=("study-a",),
        )

    with pytest.raises(InputDataError, match="no score rows"):
        _prepare_catalogue(
            tmp_path,
            [],
            [_catalogue_meta("study-a")],
            study_ids=("study-a",),
        )


def test_metadata_eligible_study_with_only_invalid_rows_is_an_empty_fit_input(
    tmp_path: Path,
) -> None:
    scores = [
        _catalogue_score("study-a", "1", "NA"),
        _catalogue_score("study-a", "2", "1.0", hgvs_pro="NA"),
    ]
    with _prepare_catalogue(
        tmp_path,
        scores,
        [_catalogue_meta("study-a")],
        study_ids=("study-a",),
        chunk_size=1,
    ) as prepared:
        assert prepared.study_counts == {"study-a": 0}
        assert prepared.study_qc["study-a"]["raw_rows"] == 2
        assert prepared.study_qc["study-a"]["eligible_rows"] == 0
        assert prepared.study_qc["study-a"]["selected_rows"] == 0
        assert prepared.study_qc["study-a"]["excluded_rows"] == 2

        study_id, frame = next(prepared.iter_studies(("study-a",)))
        assert study_id == "study-a"
        assert frame.empty
        assert list(frame.columns) == [
            "dataset_id",
            "source_row",
            "hgvs_nt",
            "hgvs_pro",
            "score",
            "score_urn",
        ]
        assert str(frame["dataset_id"].dtype) == "string"
        assert str(frame["score"].dtype) == "float64"
        exclusions = pd.read_csv(
            prepared.exclusions_path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        assert exclusions["reason"].tolist() == [
            "missing_score",
            "missing_hgvs_pro",
        ]
