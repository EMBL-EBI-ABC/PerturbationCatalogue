"""Tests for native GMM validation input normalization."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from data_sources.mavedb.analysis._validation_inputs import load_inputs


def _write(path: Path, frame: pd.DataFrame) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False, na_rep="NA")
    return path


@pytest.fixture
def validation_files(tmp_path: Path) -> dict[str, Path]:
    dataset_id = "urn:mavedb:validation-1"
    metadata = _write(
        tmp_path / "metadata.tsv",
        pd.DataFrame(
            [
                {
                    "dataset_id": dataset_id,
                    "experiment_id": "urn:experiment:1",
                    "experiment_set_id": "urn:experiment-set:1",
                    "identifier_uniprot": "P12345",
                    "target_name": "Target",
                    "organism": "Homo sapiens",
                    "primary_analysis": "maves",
                    "meta_study": False,
                    "offset_uniprot": 10,
                    "taxid": 9606,
                }
            ]
        ),
    )
    native_rows = [
        (dataset_id, dataset_id, "1", "p.=", 0.99, 0.98, "neut", "neut", True),
        (
            dataset_id,
            dataset_id,
            "2",
            "p.Ala1Ala",
            0.11,
            0.91,
            "neut",
            "neut",
            True,
        ),
        (
            dataset_id,
            dataset_id,
            "3",
            "p.Gly2*",
            -0.4,
            0.2,
            "outlier",
            "neut",
            True,
        ),
        (
            dataset_id,
            dataset_id,
            "4",
            "p.Ala3Val",
            0.3,
            0.7,
            "neut",
            "neut",
            True,
        ),
        (
            dataset_id,
            dataset_id,
            "5",
            "p.Ala3Val",
            0.5,
            0.8,
            "neut",
            "neut",
            True,
        ),
        (
            dataset_id,
            dataset_id,
            "6",
            "p.Ala4Val",
            0.7,
            100.0,
            "outlier",
            "del",
            False,
        ),
    ]
    native = pd.DataFrame(
        native_rows,
        columns=[
            "score_urn",
            "dataset_id",
            "source_row",
            "hgvs_pro",
            "s",
            "w",
            "mode_density",
            "model",
            "top_model",
        ],
    )
    gmm_dir = tmp_path / "native"
    _write(gmm_dir / "score0.tsv", native)
    _write(
        gmm_dir / "fitted_params0.tsv",
        pd.DataFrame(
            {
                "score_urn": [dataset_id, dataset_id],
                "model": ["neut", "del"],
                "top_model": [True, False],
                "sigma_neut": [0.4, 0.5],
                "median": [0.1, 0.2],
                "mad": [0.7, 0.8],
            }
        ),
    )
    source_scores = _write(
        tmp_path / "source_scores.tsv",
        pd.DataFrame(
            {
                "dataset_id": [dataset_id] * 6,
                "score_urn": [dataset_id] * 6,
                "source_row": ["1", "2", "3", "4", "5", "6"],
                "hgvs_nt": ["n.=", "c.1A>G", "c.2G>T", "c.3G>T", "c.3G>T", "c.4G>T"],
                "hgvs_pro": [
                    "p.=",
                    "p.Ala1Ala",
                    "p.Gly2*",
                    "p.Ala3Val",
                    "p.Ala3Val",
                    "p.Ala4Val",
                ],
                "score": [0.99, 0.11, -0.4, 0.3, 0.5, 0.7],
                "wt_mut": [True, False, False, False, False, False],
            }
        ),
    )
    clinvar = _write(
        tmp_path / "clinvar.tsv",
        pd.DataFrame(
            {
                "uniprotAccessions": [
                    "P12345",
                    "P12345",
                    "P12345",
                    "P12345",
                    "P00001",
                ],
                "clinicalSignificances": [
                    "pathogenic",
                    "benign",
                    "likely benign",
                    "pathogenic",
                    "likely pathogenic",
                ],
                "aminoAcidPosition": [13, 13, 14, "NA", 9],
                "referenceAminoAcid": ["A", "A", "C", "A", "A"],
                "alternateAminoAcid": ["V", "V", "D", "V", "G"],
            }
        ),
    )
    gwas = _write(
        tmp_path / "gwas.tsv",
        pd.DataFrame(
            {
                "studyId": ["001", "study-2", "NA", "study-4"],
                "beta": [0.3, 0.4, 0.5, 0.6],
                "pValueMantissa": [1.2, 2.3, 3.4, 4.5],
                "pValueExponent": [-8, -9, -7, -6],
                "uniprotAccessions": ["P12345", "P12345", "P12345", "NA"],
                # The amino-acid position is the join coordinate; this extra
                # genomic coordinate must not shadow it during normalization.
                "position": [123456, 234567, 345678, 456789],
                "aminoAcidPosition": [13, 13, 13, 13],
                "referenceAminoAcid": ["A", "A", "A", "A"],
                "alternateAminoAcid": ["V", "V", "V", "V"],
            }
        ),
    )
    return {
        "metadata": metadata,
        "gmm_dir": gmm_dir,
        "source_scores": source_scores,
        "clinvar": clinvar,
        "gwas": gwas,
    }


def _load(files: dict[str, Path]):
    return load_inputs(
        metadata=files["metadata"],
        gmm_dir=files["gmm_dir"],
        source_scores=files["source_scores"],
        clinvar=files["clinvar"],
        gwas=files["gwas"],
    )


def test_load_inputs_preserves_observations_and_uses_source_control_flags(
    validation_files: dict[str, Path],
) -> None:
    inputs = _load(validation_files)

    assert len(inputs.scores) == 5
    assert inputs.scores["source_row"].tolist() == ["1", "2", "3", "4", "5"]
    assert inputs.scores["dataset_id"].nunique() == 1
    assert inputs.scores["hgvs_pro"].tolist().count("p.Ala3Val") == 2
    assert inputs.scores.loc[inputs.scores.source_row.eq("1"), "wt_mut"].item()
    assert inputs.scores.loc[inputs.scores.source_row.eq("2"), "synonymous_mut"].item()
    assert inputs.scores.loc[inputs.scores.source_row.eq("3"), "nonsense_mut"].item()
    assert inputs.scores.loc[inputs.scores.source_row.eq("1"), "position"].isna().all()
    assert inputs.scores.loc[inputs.scores.source_row.eq("4"), "position"].item() == 13
    assert inputs.scores["w"].tolist() == pytest.approx([0.98, 0.91, 0.2, 0.7, 0.8])
    assert inputs.scores["identifier_uniprot"].eq("P12345").all()
    assert inputs.params.loc[0, ["sigma_neut", "median", "mad"]].tolist() == [
        0.4,
        0.1,
        0.7,
    ]
    assert len(inputs.paths) == 6


def test_reference_tables_combine_clinvar_and_preserve_gwas_duplicates(
    validation_files: dict[str, Path],
) -> None:
    inputs = _load(validation_files)

    clinvar_variant = inputs.clinvar.loc[
        inputs.clinvar.identifier_uniprot.eq("P12345") & inputs.clinvar.position.eq(13)
    ].iloc[0]
    assert clinvar_variant.clnsig == "conflicting classifications of pathogenicity"
    assert "P00001" in set(inputs.clinvar.identifier_uniprot)
    assert not inputs.clinvar.identifier_uniprot.isna().any()

    assert len(inputs.gwas) == 3
    assert inputs.gwas.position.tolist() == [13, 13, 13]
    assert inputs.gwas.beta.tolist() == pytest.approx([0.3, 0.4, 0.5])
    assert inputs.gwas.study_id.iloc[0] == "001"
    assert inputs.gwas.study_id.isna().sum() == 1


def test_reference_na_sentinels_are_missing_but_ids_remain_strings(
    validation_files: dict[str, Path],
) -> None:
    gwas = pd.read_csv(validation_files["gwas"], sep="\t", keep_default_na=False)
    for column in ("studyId", "uniprotAccessions", "beta"):
        gwas[column] = gwas[column].astype("string")
    gwas.loc[0, "studyId"] = "NA"
    gwas.loc[2, "studyId"] = "NA"
    gwas.loc[2, "uniprotAccessions"] = "NA"
    gwas.loc[2, "beta"] = "NA"
    _write(validation_files["gwas"], gwas)
    clinvar = pd.read_csv(validation_files["clinvar"], sep="\t", keep_default_na=False)
    clinvar["aminoAcidPosition"] = clinvar["aminoAcidPosition"].astype("string")
    clinvar.loc[0, "aminoAcidPosition"] = "NA"
    _write(validation_files["clinvar"], clinvar)

    inputs = _load(validation_files)

    assert inputs.gwas.study_id.isna().sum() == 1
    assert "NA" not in set(inputs.gwas.identifier_uniprot.dropna())
    assert inputs.gwas.beta.notna().all()
    assert not inputs.clinvar.position.isna().any()


def test_empty_top_model_selection_returns_empty_score_and_parameter_frames(
    validation_files: dict[str, Path],
) -> None:
    native_path = validation_files["gmm_dir"] / "score0.tsv"
    native = pd.read_csv(native_path, sep="\t")
    native["top_model"] = False
    _write(native_path, native)
    params_path = validation_files["gmm_dir"] / "fitted_params0.tsv"
    params = pd.read_csv(params_path, sep="\t")
    params["top_model"] = False
    _write(params_path, params)

    inputs = _load(validation_files)

    assert inputs.scores.empty
    assert inputs.params.empty
    assert {"dataset_id", "source_row", "synonymous_mut", "nonsense_mut"}.issubset(
        inputs.scores.columns
    )


def test_source_score_identity_and_duplicate_checks(
    validation_files: dict[str, Path],
) -> None:
    source = pd.read_csv(
        validation_files["source_scores"], sep="\t", keep_default_na=False
    )
    base_source = source.copy()
    source.loc[source.source_row.astype(str).eq("2"), "hgvs_pro"] = "p.Ala9Val"
    _write(validation_files["source_scores"], source)
    with pytest.raises(ValueError, match="source HGVS does not match"):
        _load(validation_files)

    source.loc[source.source_row.astype(str).eq("2"), "hgvs_pro"] = "p.Ala1Ala"
    _write(
        validation_files["source_scores"],
        pd.concat([source, source.iloc[[1]]], ignore_index=True),
    )
    with pytest.raises(ValueError, match="duplicate selected"):
        _load(validation_files)

    source = source.loc[source.source_row.astype(str).ne("3")]
    _write(validation_files["source_scores"], source)
    with pytest.raises(ValueError, match="missing selected score identities"):
        _load(validation_files)

    source = base_source.copy()
    source.loc[source.source_row.astype(str).eq("3"), "score"] = -0.5
    _write(validation_files["source_scores"], source)
    with pytest.raises(ValueError, match="source score does not match"):
        _load(validation_files)


def test_missing_source_schema_and_native_identity_fail_clearly(
    validation_files: dict[str, Path],
) -> None:
    source = pd.read_csv(validation_files["source_scores"], sep="\t")
    _write(validation_files["source_scores"], source.drop(columns="wt_mut"))
    with pytest.raises(ValueError, match="wt_mut"):
        _load(validation_files)

    _write(validation_files["source_scores"], source)
    native_path = validation_files["gmm_dir"] / "score0.tsv"
    native = pd.read_csv(native_path, sep="\t")
    native.loc[0, "dataset_id"] = "urn:mavedb:wrong"
    _write(native_path, native)
    with pytest.raises(ValueError, match="dataset_id does not match score_urn"):
        _load(validation_files)
