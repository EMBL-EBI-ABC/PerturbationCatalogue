"""Verify selected metadata, complete exports and corrected R statistics."""

import copy
import csv
import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "process_mavedb.py"
SPEC = importlib.util.spec_from_file_location("process_mavedb", SCRIPT)
process_mavedb = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(process_mavedb)


def make_target(category: str, *, identifiers: bool = True) -> dict:
    return {
        "id": 7,
        "name": "TEST",
        "category": category,
        "externalIdentifiers": (
            [{"identifier": {"dbName": "UniProt", "identifier": "P12345"}, "offset": 5}]
            if identifiers
            else []
        ),
        "targetSequence": {
            "sequenceType": "dna",
            "sequence": "ATGGCTTAA",
            "label": "Test sequence",
            "taxonomy": {"code": 9606, "taxId": 9606, "organismName": "Homo sapiens"},
        },
    }


@pytest.fixture
def dump(tmp_path: Path) -> tuple[Path, Path]:
    root = tmp_path / "dump"
    (root / "csv").mkdir(parents=True)
    cases = [
        (
            "urn:mavedb:00000001-a-1",
            make_target("protein_coding"),
            [
                ("n.1A>T", None, "p.Ala1Val", 1),
                ("n.2A>T", None, "p.Ala1Val", 3),
                ("n.3A>A", None, "p.Ala1Ala", 4),
                (None, None, "p.Ala1Ter", 0),
                (None, None, "p.Ala1del", 2),
                (None, None, "p.Ala1delinsGly", 6),
                (None, None, "p.[Ala1Val;Gly2Asp]", 5),
                (None, None, "p.[Ala1Val;Gly2Asp;Met3Leu]", 7),
                (None, None, "p.=", 8),
                (None, None, "p.Ala3Val", "NA"),
            ],
        ),
        (
            "urn:mavedb:00000002-0-1",
            make_target("regulatory", identifiers=False),
            [
                ("n.1A>T", None, None, 2),
                ("n.[1A>T;2C>G]", None, None, 4),
                ("n.=", None, None, 6),
                ("n.(=)", None, None, 8),
            ],
        ),
        (
            "urn:mavedb:00000003-a-1",
            make_target("protein_coding"),
            [
                ("g.4A>A", "r.=", None, 1),
                ("g.5G>A", "r.5g>a", None, 3),
            ],
        ),
        (
            "urn:mavedb:00000004-a-1",
            make_target("other_noncoding", identifiers=False),
            [
                ("g.7A>C", None, None, 5),
            ],
        ),
        (
            "urn:mavedb:00001237-a-1",
            make_target("protein_coding"),
            [
                (None, None, "p.Ala1Val", 100),
            ],
        ),
        (
            "urn:mavedb:00000005-a-1",
            make_target("protein_coding"),
            [
                ("n.1A>T", None, None, 200),
            ],
        ),
    ]
    experiment_sets = []
    publication = {"dbName": "PubMed", "identifier": "123"}
    for urn, target, rows in cases:
        score_set = {
            "urn": urn,
            "title": 'Title with a tab\tand "quotes"',
            "shortDescription": "Line one\nLine two",
            "abstractText": "Abstract",
            "methodText": "Shared method",
            "numVariants": len(rows),
            "primaryPublicationIdentifiers": [publication],
            "private": False,
            "creationDate": "2020-01-01",
            "publishedDate": "2020-01-01",
            "targetGenes": [target],
            "mappingState": "success",
            "extraMetadata": {"shared": "same", "contrast": "score", "score_only": 1},
            "scoreCalibrations": [{"id": 1, "label": "calibration"}],
        }
        experiment_sets.append(
            {
                "urn": urn.rsplit("-", 2)[0],
                "experiments": [
                    {
                        "urn": urn.rsplit("-", 1)[0],
                        "title": score_set["title"],
                        "abstractText": "Abstract",
                        "extraMetadata": {
                            "shared": "same",
                            "contrast": "experiment",
                            "parent_only": 2,
                        },
                        "methodText": (
                            "Experiment method"
                            if urn.endswith("01-a-1")
                            else "Shared method"
                        ),
                        "primaryPublicationIdentifiers": [
                            publication,
                            {"identifier": "456", "dbName": "PubMed"},
                        ],
                        "scoreSets": [score_set],
                    }
                ],
            }
        )
        with (
            root / "csv" / (urn.replace("urn:mavedb:", "urn-mavedb-") + ".scores.csv")
        ).open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(
                ["accession", "hgvs_nt", "hgvs_splice", "hgvs_pro", "score"]
            )
            for index, row in enumerate(rows, 1):
                writer.writerow([f"{urn}#{index}", *row])
    (root / "main.json").write_text(
        json.dumps(
            {"title": "Dump", "asOf": "2026-01-01", "experimentSets": experiment_sets}
        )
    )
    taxonomy = tmp_path / "taxcat.dmp"
    taxonomy.write_text("E\t9606\t9606\n")
    return root, taxonomy


@pytest.fixture
def analysis(dump: tuple[Path, Path], tmp_path: Path) -> Path:
    source, taxonomy = dump
    output = tmp_path / "processed"
    assert process_mavedb.process_mavedb(source, output, taxonomy_path=taxonomy) == {
        "datasets": 4,
        "scores": 17,
    }
    return output


def metadata(output: Path) -> pd.DataFrame:
    return pd.read_csv(output / "metadata.tsv", sep="\t").set_index("dataset_id")


def test_complete_scores_and_dataset_exclusions(analysis: Path) -> None:
    scores = pd.read_csv(analysis / "scores.tsv", sep="\t")
    meta = metadata(analysis)
    assert len(scores) == 17 and len(meta) == 4
    assert set(scores.dataset_id) == set(meta.index)
    assert scores.dataset_id.str.contains("00001237|00000005").sum() == 0
    assert len(scores[scores.score.isna()]) == 1
    assert not scores[["dataset_id", "source_row"]].duplicated().any()
    assert scores.variant_num.notna().all()
    amino_acids = scores.set_index("hgvs_pro")
    assert scores.columns[scores.columns.get_loc("ref_aa_abbr") :][:5].tolist() == [
        "ref_aa_abbr",
        "ref_aa_sym",
        "position",
        "alt_aa_abbr",
        "alt_aa_sym",
    ]
    assert amino_acids.loc["p.Ala1Val", "ref_aa_sym"].eq("A").all()
    assert amino_acids.loc["p.Ala1Val", "alt_aa_sym"].eq("V").all()
    assert amino_acids.at["p.Ala1Ala", "alt_aa_sym"] == "A"
    assert amino_acids.at["p.Ala1Ter", "alt_aa_sym"] == "stop"
    assert pd.isna(amino_acids.at["p.[Ala1Val;Gly2Asp]", "ref_aa_sym"])
    assert pd.isna(amino_acids.at["p.[Ala1Val;Gly2Asp]", "alt_aa_sym"])
    assert "score_urn" not in scores and "score_urn" not in meta
    assert {"accession", "urn", "Gene", "numVariants"}.isdisjoint(meta.columns)
    row = meta.loc["urn:mavedb:00000001-a-1"]
    assert row.n_variants_reported == row.n_variants == 10
    assert row.n_scored_variants == row.n_analyzed_variants == 9
    assert row.n_missing_scores == 1


def test_source_metadata_matches_reference_extractors(analysis: Path) -> None:
    meta = metadata(analysis)
    row = meta.loc["urn:mavedb:00000001-a-1"]
    columns = [meta.index.name, *meta.columns]
    assert columns[:7] == [
        "dataset_id",
        "experiment_id",
        "experiment_set_id",
        "title",
        "description",
        "abstract",
        "n_variants_reported",
    ]
    source_count = columns.index("analysis_types")
    assert set(columns[:source_count]) == set(process_mavedb.SOURCE_COLUMNS)
    assert set(process_mavedb.DERIVED_COLUMNS) <= set(columns[source_count:])
    assert columns[source_count:] != sorted(columns[source_count:])
    assert "targets" not in columns
    assert row.title == 'Title with a tab\\tand "quotes"'
    assert row.description == "Line one\\nLine two"
    assert row.abstract == "Abstract"
    assert row.target_name == "TEST" and row.target_category == "protein_coding"
    assert str(row.taxid) == "9606" and row.kingdom == "Eukaryota"
    assert row.sequence_type == "dna" and row.sequence == "ATGGCTTAA"
    assert row.label == "Test sequence"
    assert row.identifier_uniprot == "P12345" and row.offset_uniprot == 5
    assert row.derived_protein_sequence == "MA*"


def test_corrected_r_aggregation_and_table_layout(analysis: Path) -> None:
    singles = pd.read_csv(analysis / "maves/singles.tsv", sep="\t")
    valine = singles[singles.mut == "V"].iloc[0]
    assert len(singles) == 5
    assert valine.position == 6 and valine.score == 2 and valine.n == 2
    assert valine.sd == pytest.approx(2**0.5)
    wide = pd.read_csv(analysis / "maves/wide.tsv", sep="\t").iloc[0]
    assert wide.synonymous_score == 4 and wide.missing == 17
    row = metadata(analysis).loc["urn:mavedb:00000001-a-1"]
    assert row.completeness == pytest.approx(3 / 20)
    assert row.completeness_missense == pytest.approx(2 / 19)
    assert row.mean_variant_reps == pytest.approx(1.2)
    doubles = pd.read_csv(analysis / "maves/doubles.tsv", sep="\t")
    assert len(doubles) == 7
    assert "p.=" in set(doubles.hgvs_pro)
    assert not doubles.hgvs_pro.str.contains("Met3Leu").any()
    columns = wide.index.tolist()
    for metric in ["score", "n", "sd"]:
        assert (
            columns.index(f"Y_{metric}")
            < columns.index(f"del_{metric}")
            < columns.index(f"stop_{metric}")
        )
    assert not (analysis / "maves/meta.tsv").exists()
    assert not (analysis / "maves/full.tsv").exists()
    assert len(list(analysis.rglob("*.tsv"))) == 5


def test_default_outputs_and_cleanup_of_managed_legacy_files(
    dump: tuple[Path, Path], analysis: Path
) -> None:
    source, taxonomy = dump
    legacy = analysis / "mpras"
    legacy.mkdir()
    (legacy / "full.tsv").write_text("stale")
    keep = legacy / "user-notes.txt"
    keep.write_text("keep")
    process_mavedb.process_mavedb(source, analysis, taxonomy_path=taxonomy)
    assert set(p.name for p in analysis.rglob("*.tsv")) == {
        "scores.tsv",
        "metadata.tsv",
        "singles.tsv",
        "doubles.tsv",
        "wide.tsv",
    }
    assert keep.read_text() == "keep"


def test_cli_generates_tables_by_default_and_can_limit_to_canonical(
    dump: tuple[Path, Path], tmp_path: Path, monkeypatch
) -> None:
    source, taxonomy = dump
    for name, arguments in (("default", []), ("canonical", ["--no-tables"])):
        output = tmp_path / name
        monkeypatch.setattr(
            "sys.argv",
            [
                "process_mavedb.py",
                "--input",
                str(source),
                "--taxonomy",
                str(taxonomy),
                "--output",
                str(output),
                *arguments,
            ],
        )
        process_mavedb.main()
        assert (output / "scores.tsv").is_file()
        assert (output / "metadata.tsv").is_file()
        for table in ("singles", "doubles", "wide"):
            assert (output / "maves" / f"{table}.tsv").exists() == (not arguments)


def test_nucleotide_statistics(analysis: Path) -> None:
    meta = metadata(analysis)
    mpra = meta.loc["urn:mavedb:00000002-0-1"]
    assert mpra.n_muts == 5 and mpra.n_positions == 2 and mpra.region_length == 2
    assert (
        mpra.wt_mutants
        and mpra.single_mutations
        and mpra.multiple_mutations
        and mpra.meta_study
    )
    splicing = meta.loc["urn:mavedb:00000003-a-1"]
    assert (
        splicing.wt_mutants and splicing.single_mutations and splicing.region_start == 4
    )


def test_aliases_invalid_scores_and_uniprot_fallback(
    dump: tuple[Path, Path], tmp_path: Path
) -> None:
    source, taxonomy = dump
    main = json.loads((source / "main.json").read_text())
    target = main["experimentSets"][0]["experiments"][0]["scoreSets"][0]["targetGenes"][
        0
    ]
    target["externalIdentifiers"] = []
    target["uniprotIdFromMappedMetadata"] = "P98765"
    (source / "main.json").write_text(json.dumps(main))
    score_file = source / "csv/urn-mavedb-00000001-a-1.scores.csv"
    with score_file.open(newline="") as f:
        rows = list(csv.reader(f))
    for index, row in enumerate(rows[1:], 1):
        row[0] = f"tmp:source#{index}"
    rows[1][-1] = "invalid-number"
    with score_file.open("w", newline="") as f:
        csv.writer(f).writerows(rows)
    output = tmp_path / "new"
    process_mavedb.process_mavedb(source, output, taxonomy_path=taxonomy)
    row = metadata(output).loc["urn:mavedb:00000001-a-1"]
    assert row.source_accession_prefix == "tmp:source"
    assert row.n_invalid_scores == 1 and row.n_missing_scores == 1
    assert row.identifier_uniprot == "P98765"
    assert json.loads(row.identifier_uniprot_sources) == ["mapped_metadata"]
    assert pd.isna(row.offset_uniprot)
    scores = pd.read_csv(output / "scores.tsv", sep="\t")
    invalid = scores[scores.score_raw == "invalid-number"].iloc[0]
    assert pd.isna(invalid.score) and invalid.variant_num == 1


def test_multiple_targets_and_overlapping_categories_do_not_duplicate_scores(
    dump: tuple[Path, Path], tmp_path: Path
) -> None:
    source, taxonomy = dump
    main = json.loads((source / "main.json").read_text())
    score_set = main["experimentSets"][0]["experiments"][0]["scoreSets"][0]
    target = copy.deepcopy(score_set["targetGenes"][0])
    target["id"] = 8
    target["name"] = "SECOND"
    target["externalIdentifiers"] = [
        {"identifier": {"dbName": "RefSeq", "identifier": "NM_000002"}}
    ]
    score_set["targetGenes"].append(target)
    (source / "main.json").write_text(json.dumps(main))
    score_file = source / "csv/urn-mavedb-00000001-a-1.scores.csv"
    with score_file.open(newline="") as f:
        rows = list(csv.reader(f))
    rows[1][2] = "r.1a>u"
    with score_file.open("w", newline="") as f:
        csv.writer(f).writerows(rows)
    output = tmp_path / "multi"
    process_mavedb.process_mavedb(source, output, taxonomy_path=taxonomy)
    scores = pd.read_csv(output / "scores.tsv", sep="\t")
    assert len(scores) == 17
    meta = metadata(output)
    assert meta.index.is_unique
    row = meta.loc["urn:mavedb:00000001-a-1"]
    assert row.n_variants == 10 and row.n_analyzed_variants == 9
    assert json.loads(row.analysis_types) == ["maves", "splicing"]
    assert json.loads(row.target_name) == ["TEST", "SECOND"]
    assert json.loads(row.identifier_uniprot) == ["P12345", None]
    assert json.loads(row.offset_uniprot) == [5, None]
    assert json.loads(row.identifier_refseq) == [None, "NM_000002"]
    assert json.loads(row.derived_protein_sequence) == ["MA*", "MA*"]
    assert not any(
        column.startswith(("target_maves_", "target_mpras_", "target_splicing_"))
        for column in meta.columns
    )
    assert pd.isna(row.completeness)


def test_target_metadata_excludes_unused_nested_fields() -> None:
    target = make_target("protein_coding")
    target["recordType"] = "TargetGene"
    sequence = target["targetSequence"]
    sequence["id"] = 10
    sequence["taxonomy"]["rank"] = "species"
    external = target["externalIdentifiers"][0]
    external["id"] = 20
    external["identifier"].update(dbVersion="1", url="https://example.org")
    selected = process_mavedb.normalize_target(target)
    assert set(selected) == {
        "name",
        "category",
        "target_sequence",
        "external_identifiers",
    }
    assert selected["target_sequence"] == {
        "sequence_type": "dna",
        "sequence": "ATGGCTTAA",
        "label": "Test sequence",
        "taxonomy": {"taxid": "9606", "organism_name": "Homo sapiens"},
    }
    assert selected["external_identifiers"] == [
        {"identifier": {"db_name": "UniProt", "identifier": "P12345"}, "offset": 5}
    ]


def add_large_calibrations(source: Path) -> list[dict]:
    main = json.loads((source / "main.json").read_text())
    score_set = main["experimentSets"][0]["experiments"][0]["scoreSets"][0]
    dataset_id = score_set["urn"]
    variants = [
        {
            "urn": f"{dataset_id}#{i}",
            "hgvs_pro": f"p.Ala{i}Val",
            "id": i + 500,
            "data": {"score_data": {"score": 0.5, "sd": 0.1}},
            "recordType": "VariantEffectMeasurement",
            "creationDate": "2020-01-01",
        }
        for i in range(1, 121)
    ]
    publication = {
        "id": 10,
        "identifier": "123",
        "dbName": "PubMed",
        "abstract": "long citation " * 300,
    }
    calibrations = [
        {
            "id": i,
            "title": f"Calibration {i}",
            "thresholdSources": [publication],
            "methodSources": [publication],
            "functionalClassifications": [
                {"label": "normal", "variants": copy.deepcopy(variants)}
            ],
        }
        for i in range(2)
    ]
    score_set["scoreCalibrations"] = calibrations
    score_set["numVariants"] = len(variants)
    (source / "main.json").write_text(json.dumps(main))
    with (source / "csv/urn-mavedb-00000001-a-1.scores.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["accession", "hgvs_pro", "score"])
        for v in variants:
            writer.writerow([v["urn"], v["hgvs_pro"], 0.5])
    return calibrations


def test_metadata_is_single_line_and_fits_spreadsheet_cells(
    dump: tuple[Path, Path], tmp_path: Path
) -> None:
    source, taxonomy = dump
    add_large_calibrations(source)
    output = tmp_path / "spreadsheet"
    process_mavedb.process_mavedb(source, output, taxonomy_path=taxonomy)
    with (output / "metadata.tsv").open(newline="") as f:
        rows = list(csv.reader(f, delimiter="\t", strict=True))
    assert "score_calibrations" not in rows[0]
    assert max(len(cell) for row in rows for cell in row) <= 32767
    assert len((output / "metadata.tsv").read_text().splitlines()) == len(rows)
    assert {len(row) for row in rows} == {len(rows[0])}


def test_single_line_export_preserves_text_and_json(tmp_path: Path) -> None:
    text = 'first\tsecond\r\n"quoted" β and literal \\n'
    nested = {"note": "first\tsecond\nthird"}
    output = tmp_path / "metadata.tsv"
    process_mavedb.write_tsv(
        pd.DataFrame(
            [{"dataset_id": "test", "description": text, "targets": [nested]}]
        ),
        output,
        single_line=True,
        max_cell_chars=32767,
    )
    assert len(output.read_text().splitlines()) == 2
    with output.open(newline="") as f:
        row = next(csv.DictReader(f, delimiter="\t"))
    assert json.loads('"' + row["description"].replace('"', '\\"') + '"') == text
    assert json.loads(row["targets"]) == [nested]


def test_failure_does_not_replace_previous_exports(
    dump: tuple[Path, Path], tmp_path: Path
) -> None:
    source, taxonomy = dump
    output = tmp_path / "previous"
    output.mkdir()
    for name in ["scores.tsv", "metadata.tsv"]:
        (output / name).write_text("previous")
    (source / "csv/urn-mavedb-00000001-a-1.scores.csv").write_text(
        "hgvs_pro\np.Ala1Val\n"
    )
    with pytest.raises(ValueError, match="missing required score"):
        process_mavedb.process_mavedb(source, output, taxonomy_path=taxonomy)
    for name in ["scores.tsv", "metadata.tsv"]:
        assert (output / name).read_text() == "previous"


def test_sparse_protein_inputs_and_no_sequence(tmp_path: Path) -> None:
    target = {
        "score_urn": "urn:mavedb:1-a-1",
        "offset_uniprot": None,
    }
    scores = pd.DataFrame(
        {
            "hgvs_pro": pd.Series(["p.=", "p.Ala1Val", "p.Gly2*"], dtype="string"),
            "score": [1.0, 2.0, 3.0],
        }
    )
    singles = process_mavedb.make_singles(scores, target)
    wide = process_mavedb.make_wide(singles, target)
    assert len(wide) == 2
    assert wide["missing"].tolist() == [21, 21]
    assert wide["synonymous_score"].isna().all()
    assert process_mavedb.translate_dna("ATGA") is None
    assert process_mavedb.translate_dna(None) is None
    only_wt = process_mavedb.make_singles(scores.iloc[:1], target)
    assert only_wt.empty
    assert process_mavedb.make_wide(only_wt, target).empty

    metadata_path = tmp_path / "main.json"
    metadata_path.write_text(
        json.dumps(
            {
                "experimentSets": [
                    {
                        "experiments": [
                            {
                                "scoreSets": [
                                    {
                                        "urn": "urn:mavedb:1-a-1",
                                        "targetGenes": [
                                            {
                                                "name": "NM_000001.1",
                                                "category": "protein_coding",
                                                "targetSequence": None,
                                                "externalIdentifiers": [],
                                            }
                                        ],
                                    }
                                ]
                            }
                        ]
                    }
                ]
            }
        )
    )
    metadata = process_mavedb.load_metadata(metadata_path)["urn:mavedb:1-a-1"][0]
    assert metadata["experiment_urn"] == "urn:mavedb:1-a"
    assert metadata["taxid"] is None
    assert metadata["protein_sequence"] is None
    assert metadata["identifier_uniprot"] is None


@pytest.mark.parametrize("shuffle_columns", [False, True])
def test_synonymous_scores_use_reference_amino_acid(
    monkeypatch: pytest.MonkeyPatch, shuffle_columns: bool, tmp_path: Path
) -> None:
    if shuffle_columns:
        monkeypatch.setattr(
            process_mavedb,
            "MUTATIONS",
            sorted(process_mavedb.MUTATIONS, key=str.lower),
        )
    scores = pd.DataFrame(
        {
            "hgvs_pro": pd.Series(
                ["p.Met1=", "p.Met1Leu", "p.Glu12=", "p.Glu12Leu", "p.Val25Ter"],
                dtype="string",
            ),
            "score": [1.0, 0.477931032486363, 1.0, 0.104528826839027, 0.25],
        }
    )
    path = tmp_path / "scores.csv"
    scores.to_csv(path, index=False)
    scores = process_mavedb.read_scores(path)
    assert scores.loc[[0, 2], "ref_aa_sym"].tolist() == ["M", "E"]
    assert scores["alt_aa_sym"].tolist() == ["M", "L", "E", "L", "stop"]
    target = {"score_urn": "urn:mavedb:1-a-1", "offset_uniprot": None}
    wide = process_mavedb.make_wide(process_mavedb.make_singles(scores, target), target)
    positions = wide.set_index("position")
    assert positions.at[1, "M_score"] == positions.at[1, "synonymous_score"] == 1
    assert positions.at[12, "E_score"] == positions.at[12, "synonymous_score"] == 1
    assert positions.loc[[1, 12], "synonymous"].all()
    assert pd.isna(positions.at[25, "synonymous_score"])
    assert not positions.at[25, "synonymous"]
