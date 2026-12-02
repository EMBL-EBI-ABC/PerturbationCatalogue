import csv
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from data_sources.mavedb.analysis._variant_data import (
    GWAS_COLUMNS,
    coding_index,
    generate_gwas,
    parquet_batches,
    tsv_value,
)


def _write_parquet(path, rows):
    pq.write_table(pa.Table.from_pylist(rows), path)
    return path


def _coding_row(target, variant, accessions, position=12, wt="A", mut="V"):
    return {
        "targetId": target,
        "variantId": variant,
        "uniprotAccessions": accessions,
        "aminoAcidPosition": position,
        "referenceAminoAcid": wt,
        "alternateAminoAcid": mut,
    }


def _credible_row(variant, locus):
    return {
        "studyLocusId": locus,
        "studyId": "study-1",
        "variantId": variant,
        "chromosome": "1",
        "position": 123,
        "region": "1:100-150",
        "beta": 0.25,
        "zScore": 2.5,
        "pValueMantissa": 5.0,
        "pValueExponent": -8,
    }


def test_parquet_batches_yields_all_requested_columns_across_batches(tmp_path):
    path = _write_parquet(
        tmp_path / "rows.parquet",
        [{"variantId": str(index), "targetId": f"gene-{index}"} for index in range(5)],
    )

    batches = list(parquet_batches(path, ("targetId", "variantId"), batch_size=2))

    assert [len(batch) for batch in batches] == [2, 2, 1]
    assert batches[0][0] == {"targetId": "gene-0", "variantId": "0"}


def test_parquet_batches_reports_missing_requested_columns(tmp_path):
    path = _write_parquet(tmp_path / "rows.parquet", [{"variantId": "v1"}])

    with pytest.raises(ValueError, match=r"missing requested columns: \['targetId'\]"):
        list(parquet_batches(path, ("targetId", "variantId")))


def test_tsv_value_writes_logical_values_like_readr():
    assert tsv_value(True) == "TRUE"
    assert tsv_value(False) == "FALSE"


def test_coding_index_explodes_accessions_preserves_duplicates_and_filters_genes(
    tmp_path,
):
    coding = _write_parquet(
        tmp_path / "coding.parquet",
        [
            _coding_row("ENSG1", "v1", ["P1", "P2"]),
            _coding_row("ENSG1", "v1", ["P1"]),
            _coding_row("ENSG2", "v1", ["P3"]),
            _coding_row("ENSG3", "v-empty", None),
            _coding_row("ENSG4", "v-empty", []),
        ],
    )

    with coding_index(coding, tmp_path / "index-all", batch_size=1) as connection:
        matches = connection.execute(
            "SELECT target, variant, uniprot, position, wt, mut "
            "FROM coding WHERE variant = 'v1' ORDER BY rowid"
        ).fetchall()
        indexes = {
            row[1] for row in connection.execute("PRAGMA index_list(coding)").fetchall()
        }

    assert matches == [
        ("ENSG1", "v1", "P1", 12, "A", "V"),
        ("ENSG1", "v1", "P2", 12, "A", "V"),
        ("ENSG1", "v1", "P1", 12, "A", "V"),
        ("ENSG2", "v1", "P3", 12, "A", "V"),
    ]
    assert indexes == {"coding_variant", "coding_target_variant"}

    with coding_index(
        coding, tmp_path / "index-filtered", batch_size=2, genes=["ENSG2"]
    ) as connection:
        filtered = connection.execute("SELECT target, uniprot FROM coding").fetchall()

    assert filtered == [("ENSG2", "P3")]


def test_coding_index_accepts_scalar_accessions(tmp_path):
    coding = _write_parquet(
        tmp_path / "scalar-coding.parquet",
        [_coding_row("ENSG1", "v1", "P1")],
    )

    with coding_index(coding, tmp_path / "index") as connection:
        matches = connection.execute("SELECT uniprot FROM coding").fetchall()

    assert matches == [("P1",)]


def test_generate_gwas_keeps_all_gene_matches_and_streams_credible_batches(tmp_path):
    coding = _write_parquet(
        tmp_path / "coding.parquet",
        [
            _coding_row("ENSG1", "v1", ["P1", "P2"]),
            _coding_row("ENSG1", "v1", ["P1"]),
            _coding_row("ENSG2", "v1", ["P3"]),
            _coding_row("ENSG3", "v-empty", []),
            _coding_row("ENSG-null", None, ["P-null"], position=37),
        ],
    )
    credible = _write_parquet(
        tmp_path / "credible.parquet",
        [
            _credible_row("v1", "locus-1"),
            _credible_row("v-unmapped", "locus-2"),
            _credible_row("v1", "locus-3"),
            _credible_row("v-empty", "locus-4"),
            _credible_row(None, "locus-null"),
        ],
    )
    destination = tmp_path / "out" / "gwas.tsv"

    with coding_index(coding, tmp_path / "coding-index", batch_size=1) as connection:
        counts = generate_gwas(credible, connection, destination, batch_size=1)

    with destination.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    assert counts == {
        "coding_rows": 5,
        "credible_rows": 5,
        "matched_rows": 3,
        "rows": 9,
    }
    assert tuple(rows[0]) == GWAS_COLUMNS
    assert [row["studyLocusId"] for row in rows] == [
        "locus-1",
        "locus-1",
        "locus-1",
        "locus-1",
        "locus-3",
        "locus-3",
        "locus-3",
        "locus-3",
        "locus-null",
    ]
    assert [row["targetId"] for row in rows[:4]] == [
        "ENSG1",
        "ENSG1",
        "ENSG1",
        "ENSG2",
    ]
    assert [row["uniprotAccessions"] for row in rows[:4]] == [
        "P1",
        "P2",
        "P1",
        "P3",
    ]
    assert rows[0]["position"] == "123"
    assert rows[0]["aminoAcidPosition"] == "12"
    assert rows[-1]["variantId"] == "NA"
    assert rows[-1]["targetId"] == "ENSG-null"


def test_generate_gwas_requires_coding_schema(tmp_path):
    coding = _write_parquet(tmp_path / "coding.parquet", [{"variantId": "v1"}])
    credible = _write_parquet(
        tmp_path / "credible.parquet", [_credible_row("v1", "locus-1")]
    )

    with pytest.raises(ValueError, match="missing requested columns"):
        with coding_index(coding, tmp_path / "coding-index") as connection:
            generate_gwas(credible, connection, tmp_path / "gwas.tsv")
