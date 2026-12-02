"""Behavioral checks for local source-bundle variant processing."""

from __future__ import annotations

import json
from contextlib import contextmanager
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from data_sources.mavedb.analysis import _reference_io
from data_sources.mavedb.analysis._reference_sources import SOURCE_SCHEMA_VERSION
from data_sources.mavedb.tests.fixtures.source_references import source_file_record
from data_sources.mavedb.scripts import process_variant_data as cli


def _args(inputs: dict[str, Path], out: Path, *extra: str) -> list[str]:
    return [
        "--sources",
        str(inputs["manifest"]),
        "--out",
        str(out),
        "--batch-size",
        "1",
        *extra,
    ]


def test_all_stages_build_one_index_and_use_only_manifest_files(
    inputs: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    stale_path = inputs["root"] / "coding_variant_table" / "old-part.parquet"
    pq.write_table(
        pa.Table.from_pylist(
            [
                {
                    "targetId": "E1",
                    "variantId": "v1",
                    "uniprotAccessions": ["P1"],
                    "aminoAcidPosition": 9,
                    "referenceAminoAcid": "A",
                    "alternateAminoAcid": "T",
                }
            ]
        ),
        stale_path,
    )
    real_index = cli.coding_index
    calls: list[tuple[tuple[Path, ...], dict[str, object]]] = []

    @contextmanager
    def counted_index(paths, directory, **kwargs):
        calls.append((tuple(paths), kwargs))
        with real_index(paths, directory, **kwargs) as connection:
            yield connection

    monkeypatch.setattr(cli, "coding_index", counted_index)
    output = tmp_path / "output"
    assert cli.main(_args(inputs, output)) == 0
    assert len(calls) == 1
    assert calls[0][0] == (
        tmp_path
        / Path(
            json.loads(inputs["manifest"].read_text())["sources"]["coding_variants"][
                "files"
            ][0]["path"]
        ),
    )
    assert calls[0][1]["genes"] is None

    manifest = json.loads((output / cli.MANIFEST).read_text())
    assert manifest["stages"] == list(cli.STAGES)
    assert {stage: stats["rows"] for stage, stats in manifest["results"].items()} == {
        "clinvar": 1,
        "gwas": 1,
        "pharmacogenomics": 1,
        "drugs": 1,
        "pockets": 2,
    }
    gwas = pd.read_csv(output / "mave_gwas_variants.tsv", sep="\t")
    assert gwas.loc[0, "uniprotAccessions"] == "P1"
    assert gwas.loc[0, "position"] == 10
    assert gwas.loc[0, "aminoAcidPosition"] == 3
    pharma = pd.read_csv(output / "mave_pharmacogenomics.tsv", sep="\t")
    assert bool(pharma.loc[0, "direct_target"])
    assert pharma.loc[0, "literature"] == "123,456"
    assert "\tTRUE\t" in (output / "mave_pharmacogenomics.tsv").read_text()


def test_clinvar_only_uses_mapped_index_and_preserves_unselected_table(
    inputs: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    real_index = cli.coding_index
    calls: list[dict[str, object]] = []

    @contextmanager
    def counted_index(paths, directory, **kwargs):
        calls.append(kwargs)
        with real_index(paths, directory, **kwargs) as connection:
            yield connection

    monkeypatch.setattr(cli, "coding_index", counted_index)
    output = tmp_path / "output"
    (output / "mave_gwas_variants.tsv").parent.mkdir(parents=True)
    untouched = output / "mave_gwas_variants.tsv"
    untouched.write_text("existing\n")
    assert cli.main(_args(inputs, output, "--only", "clinvar")) == 0
    assert len(calls) == 1
    assert calls[0]["genes"] == ["E1"]
    assert untouched.read_text() == "existing\n"
    assert json.loads((output / cli.MANIFEST).read_text())["stages"] == ["clinvar"]


def test_gwas_only_needs_no_mapping_and_preserves_other_tables(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    manifest = json.loads(inputs["manifest"].read_text())
    manifest["sources"]["id_map"]["path"] = "absent-map"
    inputs["manifest"].write_text(json.dumps(manifest))
    output = tmp_path / "output"
    output.mkdir()
    previous = output / "mave_clinvar_variants.tsv"
    previous.write_text("preserved\n")
    assert cli.main(_args(inputs, output, "--only", "gwas")) == 0
    assert previous.read_text() == "preserved\n"
    assert json.loads((output / cli.MANIFEST).read_text())["stages"] == ["gwas"]


def test_clinvar_and_gwas_share_index_and_publish_portable_identities(
    inputs: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    real_index = cli.coding_index
    calls = []

    @contextmanager
    def counted_index(paths, directory, **kwargs):
        calls.append((tuple(paths), kwargs))
        with real_index(paths, directory, **kwargs) as connection:
            yield connection

    monkeypatch.setattr(cli, "coding_index", counted_index)
    output = tmp_path / "references" / "variants"
    assert (
        cli.main(
            _args(
                inputs,
                output,
                "--only",
                "clinvar",
                "gwas",
                "--manifest",
                "manifest.json",
            )
        )
        == 0
    )
    assert len(calls) == 1
    assert calls[0][1]["genes"] is None

    manifest_path = output / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    assert manifest["schema_version"] == cli.PREPARATION_SCHEMA_VERSION
    assert manifest["stages"] == ["clinvar", "gwas"]
    assert set(manifest["sources"]) == {
        "coding_variants",
        "evidence",
        "credible_sets",
        "id_map",
    }
    assert manifest["source_manifest_schema_version"] == SOURCE_SCHEMA_VERSION
    source_descriptor = manifest["source_manifest"]
    assert not Path(source_descriptor["path"]).is_absolute()
    assert (
        source_descriptor["sha256"]
        == _reference_io.file_record(inputs["manifest"])["sha256"]
    )
    assert (output / source_descriptor["path"]).resolve() == inputs[
        "manifest"
    ].resolve()
    for source in manifest["sources"].values():
        assert not Path(source["path"]).is_absolute()
        for file in source.get("files", []):
            assert not Path(file["path"]).is_absolute()
            assert len(file["sha256"]) == 64

    assert set(manifest["results"]) == {"clinvar", "gwas"}
    for result in manifest["results"].values():
        result_path = output / result["file"]
        identity = _reference_io.file_record(result_path)
        assert not Path(result["file"]).is_absolute()
        assert result["rows"] == 1
        assert result["bytes"] == identity["bytes"]
        assert result["sha256"] == identity["sha256"]


def test_manifest_cannot_overwrite_a_selected_tsv(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    output = tmp_path / "output"
    output.mkdir()
    existing = output / "mave_clinvar_variants.tsv"
    existing.write_text("keep this table\n")

    assert (
        cli.main(
            _args(
                inputs,
                output,
                "--only",
                "clinvar,gwas",
                "--manifest",
                existing.name,
            )
        )
        == 1
    )
    assert existing.read_text() == "keep this table\n"


def test_same_size_parquet_drift_is_rejected_before_publication(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    manifest = json.loads(inputs["manifest"].read_text())
    descriptor = manifest["sources"]["coding_variants"]["files"][0]
    coding_path = tmp_path / descriptor["path"]
    original_size = coding_path.stat().st_size
    row = pq.read_table(coding_path).to_pylist()[0]
    row["variantId"] = "v2"
    pq.write_table(
        pa.Table.from_pylist([row]),
        coding_path,
        compression="NONE",
        use_dictionary=False,
        write_statistics=False,
    )
    assert coding_path.stat().st_size == original_size

    output = tmp_path / "stale-source-output"
    assert cli.main(_args(inputs, output)) == 1
    assert not output.exists()


def test_missing_source_and_empty_file_list_fail_before_publication(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    manifest = json.loads(inputs["manifest"].read_text())
    manifest["sources"].pop("evidence")
    inputs["manifest"].write_text(json.dumps(manifest))
    output = tmp_path / "missing-source"
    assert cli.main(_args(inputs, output)) == 1
    assert not output.exists()

    manifest = json.loads(json.dumps(manifest))
    manifest["sources"]["evidence"] = {
        "path": (inputs["root"] / "evidence_eva").relative_to(tmp_path).as_posix(),
        "files": [],
    }
    inputs["manifest"].write_text(json.dumps(manifest))
    assert cli.main(_args(inputs, tmp_path / "empty-file-list")) == 1


def test_invalid_later_stage_preserves_previous_outputs(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    output = tmp_path / "output"
    assert cli.main(_args(inputs, output)) == 0
    previous = {path.name: path.read_bytes() for path in output.iterdir()}
    bad_file = inputs["root"] / "drug_molecule" / "part.parquet"
    pq.write_table(pa.table({"bad": [1]}), bad_file)
    manifest = json.loads(inputs["manifest"].read_text())
    manifest["sources"]["drugs"]["files"] = [source_file_record(bad_file, tmp_path)]
    inputs["manifest"].write_text(json.dumps(manifest))
    assert cli.main(_args(inputs, output)) == 1
    assert {path.name: path.read_bytes() for path in output.iterdir()} == previous


def test_duplicate_mapping_rows_are_preserved_for_drug_joins(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    inputs["map"].write_text("From\tTo\nP1\tE1.7\nP1\tE1.7\n")
    manifest = json.loads(inputs["manifest"].read_text())
    manifest["sources"]["id_map"] = source_file_record(inputs["map"], tmp_path)
    inputs["manifest"].write_text(json.dumps(manifest))
    output = tmp_path / "output"
    assert cli.main(_args(inputs, output)) == 0
    result = json.loads((output / cli.MANIFEST).read_text())["results"]
    assert result["drugs"]["rows"] == 2


def test_publish_tables_rolls_back_tables_and_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    output, staged = tmp_path / "output", tmp_path / "staged"
    output.mkdir()
    staged.mkdir()
    for name in ("mave_gwas_variants.tsv", cli.MANIFEST):
        (output / name).write_text("previous")
        (staged / name).write_text("new")
    real_replace = _reference_io.os.replace

    def fail_manifest(source, destination):
        if Path(source) == staged / cli.MANIFEST:
            raise OSError("injected publication error")
        real_replace(source, destination)

    monkeypatch.setattr(_reference_io.os, "replace", fail_manifest)
    with pytest.raises(OSError, match="injected"):
        _reference_io.publish_tables(
            staged,
            output,
            manifest=cli.MANIFEST,
            managed={Path("mave_gwas_variants.tsv")},
        )
    assert all(path.read_text() == "previous" for path in output.iterdir())
