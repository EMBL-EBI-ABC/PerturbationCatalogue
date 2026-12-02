"""Tests for the streamed ClinVar reference export."""

from __future__ import annotations

import csv
import json

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from data_sources.mavedb.analysis._variant_data import (
    CLINVAR_COLUMNS,
    coding_index,
    generate_clinvar,
    tsv_value,
)


def _write_parquet(path, rows):
    pq.write_table(pa.Table.from_pylist(rows), path)
    return path


def _read_tsv(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def _coding_row(target, variant, accessions):
    return {
        "targetId": target,
        "variantId": variant,
        "uniprotAccessions": accessions,
        "aminoAcidPosition": 12,
        "referenceAminoAcid": "A",
        "alternateAminoAcid": "V",
    }


def test_generate_clinvar_preserves_list_expansion_duplicates_and_left_join(
    tmp_path,
):
    coding = _write_parquet(
        tmp_path / "coding.parquet",
        [
            _coding_row("E1", "v1", ["P1", "P1ALT"]),
            _coding_row("E1", "v1", ["P1"]),
            _coding_row("E2", "v2", ["P2"]),
            _coding_row("E9", "excluded", ["P9"]),
        ],
    )
    evidence = _write_parquet(
        tmp_path / "evidence.parquet",
        [
            {
                "targetId": "E1",
                "variantId": "v1",
                "clinicalSignificances": ["pathogenic", "likely pathogenic"],
                "variantEffect": {"score": 0.2},
            },
            {
                "targetId": "E2",
                "variantId": "v2",
                "clinicalSignificances": ["benign"],
                "variantEffect": None,
            },
            {
                "targetId": "E1",
                "variantId": "unmatched",
                "clinicalSignificances": ["uncertain significance"],
                "variantEffect": None,
            },
            {
                "targetId": "E1",
                "variantId": "empty",
                "clinicalSignificances": [],
                "variantEffect": None,
            },
            {
                "targetId": "E9",
                "variantId": "excluded",
                "clinicalSignificances": ["pathogenic"],
                "variantEffect": None,
            },
        ],
    )
    mapping = pd.DataFrame({"To": ["E1", "E2"]})
    destination = tmp_path / "output" / "clinvar.tsv"

    with coding_index(coding, tmp_path / "index", batch_size=1) as connection:
        stats = generate_clinvar(
            evidence, connection, mapping, destination, batch_size=1
        )

    header, rows = _read_tsv(destination)
    frame = pd.DataFrame(rows)
    assert header == list(CLINVAR_COLUMNS)
    assert stats == {"coding_rows": 4, "evidence_rows": 4, "rows": 8}
    matching = frame.loc[frame.variantId.eq("v1")]
    assert len(matching) == 6
    assert matching.uniprotAccessions.eq("P1").sum() == 4
    assert matching.uniprotAccessions.eq("P1ALT").sum() == 2
    assert set(matching.clinicalSignificances) == {
        "pathogenic",
        "likely pathogenic",
    }
    assert json.loads(matching.variantEffect.iloc[0]) == {"score": 0.2}
    assert (
        frame.loc[frame.variantId.eq("unmatched"), "uniprotAccessions"].eq("NA").all()
    )
    assert not frame.variantId.isin(["empty", "excluded"]).any()


def test_generate_clinvar_allows_absent_optional_evidence_columns(tmp_path):
    coding = _write_parquet(
        tmp_path / "coding.parquet", [_coding_row("E1", "v1", ["P1"])]
    )
    evidence = _write_parquet(
        tmp_path / "evidence.parquet",
        [
            {
                "targetId": "E1",
                "variantId": "v1",
                "clinicalSignificances": ["benign"],
            }
        ],
    )
    mapping = pd.DataFrame({"To": ["E1"]})
    destination = tmp_path / "clinvar.tsv"

    with coding_index(coding, tmp_path / "index") as connection:
        stats = generate_clinvar(evidence, connection, mapping, destination)

    header, rows = _read_tsv(destination)
    assert header == list(CLINVAR_COLUMNS)
    assert stats == {"coding_rows": 1, "evidence_rows": 1, "rows": 1}
    assert rows[0]["clinicalSignificances"] == "benign"
    assert rows[0]["variantHgvsId"] == "NA"
    assert rows[0]["variantFunctionalConsequenceId"] == "NA"


def test_tsv_value_serializes_variant_reference_values_consistently():
    assert tsv_value(True) == "TRUE"
    assert tsv_value(False) == "FALSE"
    assert tsv_value(None) == "NA"
    assert tsv_value({"z": 1, "a": 2}) == '{"a":2,"z":1}'
