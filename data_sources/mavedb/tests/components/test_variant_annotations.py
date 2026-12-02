"""Tests for the streamed variant annotation exports."""

from __future__ import annotations

import csv
import sqlite3

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from data_sources.mavedb.analysis._variant_annotations import (
    DRUG_OUTPUT_COLUMNS,
    PHARMACOGENOMICS_OUTPUT_COLUMNS,
    generate_drugs,
    generate_pharmacogenomics,
    generate_pockets,
)
from data_sources.mavedb.analysis._variant_data import coding_index


def _write_parquet(path, rows):
    pq.write_table(pa.Table.from_pylist(rows), path)
    return path


def _read_tsv(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def _pharma_row(**overrides):
    row = {
        "targetFromSourceId": "ENSG_TARGET",
        "variantId": "variant-1",
        "drugs": [{"drugFromSource": "Drug A", "drugId": "CHEMBL1"}],
        "genotypeId": "genotype-1",
        "genotype": "AA",
        "genotypeAnnotationText": "homozygous reference",
        "directionality": "increased",
        "evidenceLevel": "1A",
        "variantFunctionalConsequenceId": "SO:0001583",
        "studyId": "study-1",
        "phenotypeFromSourceId": "trait-1",
        "phenotypeText": "response",
        "pgxCategory": "efficacy",
        "literature": ["PMID:1", "PMID:2"],
        "isDirectTarget": True,
    }
    row.update(overrides)
    return row


def test_pharmacogenomics_explodes_drugs_and_preserves_coding_duplicates(tmp_path):
    pharma = _write_parquet(
        tmp_path / "pharma.parquet",
        [
            _pharma_row(
                drugs=[
                    {"drugFromSource": "Drug A", "drugId": "CHEMBL1"},
                    {"drugFromSource": "Drug B", "drugId": "CHEMBL2"},
                ]
            ),
            _pharma_row(variantId="variant-empty", drugs=[]),
            _pharma_row(targetFromSourceId="ENSG_UNMATCHED"),
        ],
    )
    coding = _write_parquet(
        tmp_path / "coding.parquet",
        [
            {
                "targetId": "ENSG_TARGET",
                "variantId": "variant-1",
                "uniprotAccessions": ["P11111"],
                "aminoAcidPosition": 10,
                "referenceAminoAcid": "A",
                "alternateAminoAcid": "V",
            },
            {
                "targetId": "ENSG_TARGET",
                "variantId": "variant-1",
                "uniprotAccessions": ["P11111"],
                "aminoAcidPosition": 10,
                "referenceAminoAcid": "A",
                "alternateAminoAcid": "V",
            },
            {
                "targetId": "ENSG_TARGET",
                "variantId": "variant-empty",
                "uniprotAccessions": ["P22222"],
                "aminoAcidPosition": 11,
                "referenceAminoAcid": "G",
                "alternateAminoAcid": "D",
            },
        ],
    )
    # The mapped target differs from the source target; R's final semi-join
    # filters by UniProt accession alone. Duplicate map rows do not multiply it.
    mapping = pd.DataFrame(
        {"From": ["P11111", "P11111"], "To": ["ENSG_MAPPED.1", "ENSG_MAPPED.1"]}
    )
    destination = tmp_path / "mave_pharmacogenomics.tsv"

    with coding_index(coding, tmp_path / "coding-index", batch_size=1) as connection:
        result = generate_pharmacogenomics(
            pharma, connection, mapping, destination, batch_size=1
        )

    header, rows = _read_tsv(destination)
    assert result == {"rows": 4}
    assert tuple(header) == PHARMACOGENOMICS_OUTPUT_COLUMNS
    assert [row["drug"] for row in rows] == [
        "Drug A",
        "Drug A",
        "Drug B",
        "Drug B",
    ]
    assert {row["uniprot_id"] for row in rows} == {"P11111"}
    assert {row["ensembl_id"] for row in rows} == {"ENSG_TARGET"}
    assert {row["direct_target"] for row in rows} == {"TRUE"}
    assert {row["genotypeId"] for row in rows} == {"genotype-1"}
    assert {row["genotype_id"] for row in rows} == {"genotype-1"}
    assert {row["literature"] for row in rows} == {"PMID:1,PMID:2"}


def test_pharmacogenomics_reads_direct_target_from_nested_drug_struct(tmp_path):
    row = _pharma_row(
        drugs=[
            {
                "drugFromSource": "Drug A",
                "drugId": "CHEMBL1",
                "isDirectTarget": False,
            }
        ]
    )
    row.pop("isDirectTarget")
    pharma = _write_parquet(
        tmp_path / "pharma.parquet",
        [row],
    )
    coding = _write_parquet(
        tmp_path / "coding.parquet",
        [
            {
                "targetId": "ENSG_TARGET",
                "variantId": "variant-1",
                "uniprotAccessions": ["P11111"],
                "aminoAcidPosition": 10,
                "referenceAminoAcid": "A",
                "alternateAminoAcid": "V",
            }
        ],
    )
    mapping = pd.DataFrame({"From": ["P11111"], "To": ["ENSG_MAPPED"]})
    destination = tmp_path / "mave_pharmacogenomics.tsv"

    with coding_index(coding, tmp_path / "coding-index") as connection:
        result = generate_pharmacogenomics(pharma, connection, mapping, destination)

    _, rows = _read_tsv(destination)
    assert result == {"rows": 1}
    assert rows[0]["direct_target"] == "FALSE"


def test_pharmacogenomics_rejects_missing_nested_drug_fields(tmp_path):
    pharma = _write_parquet(
        tmp_path / "pharma.parquet",
        [_pharma_row(drugs=[{"drugFromSource": "Drug A", "isDirectTarget": True}])],
    )
    coding = tmp_path / "unused-coding.parquet"
    mapping = pd.DataFrame({"From": ["P11111"], "To": ["ENSG_TARGET"]})

    connection = sqlite3.connect(":memory:")
    try:
        with pytest.raises(
            ValueError, match="drugs structs are missing required fields"
        ):
            generate_pharmacogenomics(pharma, connection, mapping, tmp_path / "out.tsv")
    finally:
        connection.close()


def test_drugs_explodes_linked_targets_and_multiplies_mapping_duplicates(tmp_path):
    drugs = _write_parquet(
        tmp_path / "drugs.parquet",
        [
            {
                "linkedTargets": {"count": 3, "rows": ["ENSG0001", "ENSG0002"]},
                "id": "CHEMBL1",
                "name": "Drug One",
                "canonicalSmiles": "C",
                "inchiKey": "KEY",
                "drugType": "small molecule",
                "blackBoxWarning": False,
                "yearOfFirstApproval": 2020,
                "maximumClinicalTrialPhase": 4,
                "isApproved": True,
                "hasBeenWithdrawn": False,
                "synonyms": ["Alias A", "Alias B"],
                "description": "description",
            },
            {
                "linkedTargets": {"count": 0, "rows": []},
                "id": "CHEMBL_EMPTY",
                "name": "Empty target list",
                "canonicalSmiles": None,
                "inchiKey": None,
                "drugType": None,
                "blackBoxWarning": None,
                "yearOfFirstApproval": None,
                "maximumClinicalTrialPhase": None,
                "isApproved": None,
                "hasBeenWithdrawn": None,
                "synonyms": [],
                "description": None,
            },
        ],
    )
    mapping = pd.DataFrame(
        {
            "From": ["P11111", "P11111", "P22222", "P33333"],
            "To": ["ENSG0001.1", "ENSG0001.2", "ENSG0001", "ENSG0002.4"],
        }
    )
    destination = tmp_path / "mave_drugs.tsv"

    result = generate_drugs(drugs, mapping, destination, batch_size=1)

    header, rows = _read_tsv(destination)
    assert result == {"rows": 4}
    assert tuple(header) == DRUG_OUTPUT_COLUMNS
    assert [row["uniprot_id"] for row in rows] == [
        "P11111",
        "P11111",
        "P22222",
        "P33333",
    ]
    assert [row["ensembl_id"] for row in rows] == [
        "ENSG0001",
        "ENSG0001",
        "ENSG0001",
        "ENSG0002",
    ]
    assert {row["target_count"] for row in rows} == {"3"}
    assert {row["black_box_warning"] for row in rows} == {"FALSE"}
    assert {row["approved"] for row in rows} == {"TRUE"}
    assert {row["synonyms"] for row in rows} == {"Alias A,Alias B"}
    assert {row["description"] for row in rows} == {"description"}


def test_pockets_explodes_residues_keeps_metric_range_and_uses_strict_cutoff(
    tmp_path,
):
    source = tmp_path / "pockets.tsv"
    pd.DataFrame(
        [
            ["P11111-model", "p1", "{1,2}", 801.5, 0.1, 5, 0.8],
            ["P11111-model", "p2", "{}", 900, 0.2, 6, 0.7],
            ["P11111-model", "p3", "{1.9}", 800, 0.3, 7, 0.6],
            ["P11111-model", "p4", "{5}", None, 0.4, 8, 0.5],
            ["P22222-model", "p5", "{6}", 999, 0.5, 9, 0.4],
        ],
        columns=[
            "struct_id",
            "pocket_id",
            "pocket_resid",
            "pocket_score_combined_scaled",
            "pocket_rad_gyration",
            "pocket_extra_metric",
            "pocket_plddt_mean",
        ],
    ).to_csv(source, sep="\t", index=False)
    mapping = pd.DataFrame({"From": ["P11111", "P11111"], "To": ["ENSG1", "ENSG1"]})
    destination = tmp_path / "mave_pockets.tsv"

    result = generate_pockets(source, mapping, destination, batch_size=2)

    header, rows = _read_tsv(destination)
    assert result == {"rows": 5}
    assert header == [
        "uniprot_id",
        "pocket_id",
        "position",
        "high_confidence",
        "pocket_score",
        "pocket_rad_gyration",
        "pocket_extra_metric",
        "pocket_plddt_mean",
    ]
    assert [(row["pocket_id"], row["position"]) for row in rows] == [
        ("p1", "1"),
        ("p1", "2"),
        ("p2", "NA"),
        ("p3", "1"),
        ("p4", "5"),
    ]
    assert [row["high_confidence"] for row in rows] == [
        "TRUE",
        "TRUE",
        "TRUE",
        "FALSE",
        "NA",
    ]
    assert [row["pocket_score"] for row in rows] == [
        "801.5",
        "801.5",
        "900",
        "800",
        "NA",
    ]


def test_malformed_pocket_struct_id_is_rejected(tmp_path):
    source = tmp_path / "pockets.tsv"
    pd.DataFrame(
        [["invalid", "p1", "{1}", 900, 0.1, 0.8]],
        columns=[
            "struct_id",
            "pocket_id",
            "pocket_resid",
            "pocket_score_combined_scaled",
            "pocket_rad_gyration",
            "pocket_plddt_mean",
        ],
    ).to_csv(source, sep="\t", index=False)
    mapping = pd.DataFrame({"From": ["P11111"], "To": ["ENSG1"]})

    with pytest.raises(ValueError, match="Invalid ProtVar struct_id"):
        generate_pockets(source, mapping, tmp_path / "pockets-out.tsv")


def test_annotation_generators_validate_source_schemas(tmp_path):
    pharma = _write_parquet(tmp_path / "pharma.parquet", [{"variantId": "v1"}])
    drugs = _write_parquet(tmp_path / "drugs.parquet", [{"id": "CHEMBL1"}])
    pockets = tmp_path / "pockets.tsv"
    pockets.write_text("struct_id\tpocket_id\tpocket_resid\n", encoding="utf-8")
    coding = tmp_path / "coding.parquet"
    mapping = pd.DataFrame({"From": ["P11111"], "To": ["ENSG1"]})

    connection = sqlite3.connect(":memory:")
    try:
        with pytest.raises(ValueError, match="missing requested columns"):
            generate_pharmacogenomics(
                pharma, connection, mapping, tmp_path / "pharma-out.tsv"
            )
    finally:
        connection.close()
    with pytest.raises(ValueError, match="missing requested columns"):
        generate_drugs(drugs, mapping, tmp_path / "drugs-out.tsv")
    with pytest.raises(ValueError, match="Pocket TSV is missing required columns"):
        generate_pockets(pockets, mapping, tmp_path / "pockets-out.tsv")
