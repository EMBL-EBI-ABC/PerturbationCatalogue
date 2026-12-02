"""Behavioral checks for the single-command external reference downloader."""

from __future__ import annotations

import gzip
import io
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from data_sources.mavedb.analysis import _ensembl_homology as ensembl
from data_sources.mavedb.analysis import _reference_downloads as network
from data_sources.mavedb.analysis import _reference_sources as sources
from data_sources.mavedb.scripts import download_reference_data as cli
from data_sources.mavedb.scripts import process_variant_data as processor


class Response(io.BytesIO):
    def __init__(self, data: bytes, length: int | None = None) -> None:
        super().__init__(data)
        self.headers = {"Content-Length": str(len(data) if length is None else length)}


@pytest.fixture
def remote(inputs: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    calls = []
    generation_calls = []
    payloads = {}
    arguments = [
        "--id-map",
        str(inputs["map"]),
        "--out",
        str(tmp_path / "bundle"),
        "--cache-dir",
        str(tmp_path / "cache"),
    ]
    for name, directory in {
        "coding_variants": "coding_variant_table",
        "evidence": "evidence_eva",
        "credible_sets": "credible_set",
        "pharmacogenomics": "pharmacogenomics",
        "drugs": "drug_molecule",
    }.items():
        url = f"https://example.test/{directory}/"
        payloads[url] = b'<a href="part.parquet">part.parquet</a>'
        payloads[url + "part.parquet"] = (
            inputs["root"] / directory / "part.parquet"
        ).read_bytes()
        arguments.extend(["--" + name.replace("_", "-") + "-url", url])
    url = "https://example.test/pockets.tsv.gz"
    payloads[url] = gzip.compress(inputs["pockets"].read_bytes())
    arguments.extend(["--pockets-url", url])
    metadata = tmp_path / "metadata.tsv"
    pd.DataFrame(
        {
            "dataset_id": ["mave1"],
            "experiment_id": ["experiment1"],
            "experiment_set_id": ["set1"],
            "identifier_uniprot": ["P1"],
            "target_name": ["A"],
            "organism": ["Homo sapiens"],
            "primary_analysis": ["maves"],
            "meta_study": [False],
        }
    ).to_csv(metadata, sep="\t", index=False)
    arguments.extend(["--metadata", str(metadata)])

    def request(request, timeout):
        calls.append(request.full_url)
        return Response(payloads[request.full_url])

    def homology(metadata, mapping, cache, destination, **kwargs):
        calls.append("ensembl-offline" if kwargs["offline"] else "ensembl-online")
        generation_calls.append((metadata, mapping.copy()))
        destination.write_text("target_id\tsource_id\nE1\tE1\n")
        return {"queries": 1, "rows": 1, "complete": True, "failed": [], "skipped": []}

    monkeypatch.setattr(network, "urlopen", request)
    monkeypatch.setattr(cli, "generate_homology", homology)
    return {
        "args": arguments,
        "calls": calls,
        "generation_calls": generation_calls,
        "payloads": payloads,
        "inputs": inputs,
    }


def test_one_command_downloads_every_source_then_processes_offline(
    remote, tmp_path, monkeypatch
):
    assert cli.main(remote["args"]) == 0
    path = tmp_path / "bundle" / sources.SOURCE_MANIFEST
    manifest = sources.load_sources(path)
    assert set(manifest["sources"]) == {
        *sources.SOURCE_URLS,
        "pockets",
        "id_map",
        "homology",
        "metadata",
        "homology_report",
    }
    assert len([call for call in remote["calls"] if call.startswith("https:")]) == 11
    assert remote["calls"][0] == "ensembl-online"
    assert len(remote["generation_calls"]) == 1
    assert (
        Path(manifest["sources"]["pockets"]["path"]).read_bytes()
        == remote["inputs"]["pockets"].read_bytes()
    )
    output = tmp_path / "processed"
    assert processor.main(["--sources", str(path), "--out", str(output)]) == 0
    result = json.loads((output / processor.MANIFEST).read_text())["results"]
    assert {name: value["rows"] for name, value in result.items()} == {
        "clinvar": 1,
        "gwas": 1,
        "pharmacogenomics": 1,
        "drugs": 1,
        "pockets": 2,
    }
    remote["payloads"].clear()
    remote["calls"].clear()
    remote["generation_calls"].clear()
    assert cli.main([*remote["args"], "--offline"]) == 0
    assert remote["calls"] == ["ensembl-offline"]
    assert len(remote["generation_calls"]) == 1


def test_selective_variant_download_and_joint_processing_are_offline_reusable(
    remote, tmp_path
):
    assert cli.main([*remote["args"], "--only", "clinvar,gwas"]) == 0
    manifest_path = tmp_path / "bundle" / sources.SOURCE_MANIFEST
    manifest = sources.load_sources(manifest_path)
    assert manifest["schema_version"] == sources.SOURCE_SCHEMA_VERSION
    assert set(manifest["sources"]) == {
        "coding_variants",
        "evidence",
        "credible_sets",
        "id_map",
    }
    assert len(remote["calls"]) == 6
    assert all(
        any(
            source in call
            for source in ("coding_variant_table", "evidence_eva", "credible_set")
        )
        for call in remote["calls"]
    )
    assert remote["generation_calls"] == []

    output = tmp_path / "references" / "variants"
    assert (
        processor.main(
            [
                "--sources",
                str(manifest_path),
                "--only",
                "clinvar,gwas",
                "--out",
                str(output),
                "--manifest",
                "manifest.json",
            ]
        )
        == 0
    )
    prepared = json.loads((output / "manifest.json").read_text())
    assert set(prepared["results"]) == {"clinvar", "gwas"}
    for result in prepared["results"].values():
        assert result["rows"] > 0
        assert len(result["sha256"]) == 64

    remote["payloads"].clear()
    remote["calls"].clear()
    assert cli.main([*remote["args"], "--only", "clinvar,gwas", "--offline"]) == 0
    assert remote["calls"] == []


def test_refresh_refetches_all_sources(remote):
    assert cli.main(remote["args"]) == 0
    remote["calls"].clear()
    assert cli.main([*remote["args"], "--refresh"]) == 0
    assert len([call for call in remote["calls"] if call.startswith("https:")]) == 11


def test_bundle_moves_and_processes_without_original_inputs_or_cache(remote, tmp_path):
    assert cli.main(remote["args"]) == 0
    original = tmp_path / "bundle"
    stored = json.loads((original / sources.SOURCE_MANIFEST).read_text())
    for source in stored["sources"].values():
        for record in [source, *source.get("files", [])]:
            assert not Path(record["path"]).is_absolute()
    assert "failure_report" not in stored["homology"]
    relocated = tmp_path / "relocated" / "references"
    relocated.parent.mkdir()
    shutil.move(original, relocated)
    shutil.rmtree(tmp_path / "cache", ignore_errors=True)
    remote["inputs"]["map"].unlink()
    (tmp_path / "metadata.tsv").unlink()
    remote["payloads"].clear()
    remote["calls"].clear()
    path = relocated / sources.SOURCE_MANIFEST
    assert (
        processor.main(["--sources", str(path), "--out", str(tmp_path / "result")]) == 0
    )
    loaded = sources.load_sources(path)["sources"]
    for source in loaded.values():
        assert Path(source["path"]).is_relative_to(relocated)
    assert remote["calls"] == []


def test_source_directories_expose_provider_release_and_role(tmp_path):
    assert (
        sources.reference_directory(tmp_path, "coding_variants", sources.DEFAULT_CODING)
        == tmp_path / "opentargets/25.06/coding_variants"
    )
    assert (
        sources.reference_directory(tmp_path, "evidence", sources.DEFAULT_EVIDENCE)
        == tmp_path / "opentargets/25.12/evidence_eva"
    )
    assert (
        sources.reference_directory(tmp_path, "pockets", sources.DEFAULT_POCKETS_URL)
        == tmp_path / "protvar/2024.05.28"
    )


@pytest.mark.parametrize("invalid_path", ["/outside/input.tsv", "../outside/input.tsv"])
def test_manifest_rejects_paths_outside_bundle(remote, tmp_path, invalid_path):
    assert cli.main(remote["args"]) == 0
    path = tmp_path / "bundle" / sources.SOURCE_MANIFEST
    stored = json.loads(path.read_text())
    stored["sources"]["id_map"]["path"] = invalid_path
    path.write_text(json.dumps(stored))
    with pytest.raises(ValueError, match="relative|escapes"):
        sources.load_sources(path)


def test_transfers_are_reusable_after_moving_bundle(remote, tmp_path):
    assert cli.main(remote["args"]) == 0
    relocated = tmp_path / "moved"
    shutil.move(tmp_path / "bundle", relocated)
    remote["payloads"].clear()
    remote["calls"].clear()
    assert (
        cli.main(
            [*remote["args"], "--out", str(relocated), "--offline", "--skip-homology"]
        )
        == 0
    )
    assert remote["calls"] == []


def test_cli_uses_real_homology_planner_once(remote, monkeypatch, tmp_path):
    monkeypatch.setattr(cli, "generate_homology", ensembl.generate_homology)
    metadata_reads = []
    read_metadata = ensembl.read_metadata

    def read_metadata_once(path):
        metadata_reads.append(path)
        return read_metadata(path)

    monkeypatch.setattr(ensembl, "read_metadata", read_metadata_once)
    homology_requests = []

    def cached_json(url, cache, **kwargs):
        remote["calls"].append("ensembl-online")
        homology_requests.append(url)
        return {
            "data": [
                {
                    "homologies": [
                        {
                            "taxonomy_level": "Mammalia",
                            "type": "ortholog_one2one",
                            "source": {
                                "id": "E1",
                                "species": "homo_sapiens",
                                "align_seq": "AC",
                                "perc_pos": 100,
                                "perc_id": 100,
                            },
                            "target": {
                                "id": "E2",
                                "species": "mus_musculus",
                                "align_seq": "AC",
                                "perc_pos": 100,
                                "perc_id": 100,
                            },
                        }
                    ]
                }
            ]
        }

    monkeypatch.setattr(ensembl, "cached_json", cached_json)

    assert cli.main(remote["args"]) == 0

    assert len(metadata_reads) == 1
    assert len(homology_requests) == 1
    assert remote["calls"][0] == "ensembl-online"
    bundle = tmp_path / "bundle"
    homology = pd.read_csv(bundle / cli.HOMOLOGY_FILENAME, sep="\t")
    assert len(homology) == 1
    assert homology.loc[0, "target_align_seq"] == "AC"


def test_download_failure_preserves_completed_manifest(remote, tmp_path):
    assert cli.main(remote["args"]) == 0
    path = tmp_path / "bundle" / sources.SOURCE_MANIFEST
    before = path.read_bytes()
    remote["payloads"]["https://example.test/pockets.tsv.gz"] = gzip.compress(
        b"wrong\theader\n"
    )
    assert cli.main([*remote["args"], "--refresh"]) == 1
    assert path.read_bytes() == before
    pocket = sources.load_sources(path)["sources"]["pockets"]
    assert Path(pocket["path"]).read_bytes() == remote["inputs"]["pockets"].read_bytes()


def test_real_homology_planner_rejects_missing_metadata_before_network(
    remote, tmp_path, monkeypatch
):
    monkeypatch.setattr(cli, "generate_homology", ensembl.generate_homology)
    monkeypatch.setattr(
        ensembl,
        "_write_homology_queries",
        lambda *args, **kwargs: pytest.fail(
            "invalid metadata reached Ensembl transport"
        ),
    )
    assert cli.main([*remote["args"], "--metadata", str(tmp_path / "absent")]) == 1
    assert remote["calls"] == []
    assert remote["generation_calls"] == []


def test_skip_homology_does_not_require_metadata(remote, tmp_path):
    assert (
        cli.main(
            [*remote["args"], "--metadata", str(tmp_path / "absent"), "--skip-homology"]
        )
        == 0
    )
    assert not any(call.startswith("ensembl") for call in remote["calls"])


def test_unpack_missing_or_damaged_tsv_reuses_compressed_cache(remote, tmp_path):
    assert cli.main(remote["args"]) == 0
    manifest = sources.load_sources(tmp_path / "bundle" / sources.SOURCE_MANIFEST)
    path = Path(manifest["sources"]["pockets"]["path"])
    path.write_bytes(b"damaged")
    remote["calls"].clear()
    restored = network.download_pockets(
        "https://example.test/pockets.tsv.gz", path.parent, offline=True
    )
    assert (
        Path(restored["path"]).read_bytes() == remote["inputs"]["pockets"].read_bytes()
    )
    assert remote["calls"] == []


def test_short_pocket_download_never_publishes(tmp_path, monkeypatch):
    monkeypatch.setattr(
        network, "urlopen", lambda request, timeout: Response(b"short", 100)
    )
    with pytest.raises(OSError, match="Incomplete download"):
        network.download_pockets("https://example.test/pockets.gz", tmp_path, retries=0)
    assert not list(tmp_path.rglob(sources.POCKET_FILENAME))
    assert not list(tmp_path.rglob("download.json"))


def test_offline_requires_verified_pocket_cache(tmp_path):
    with pytest.raises(FileNotFoundError, match="No verified ProtVar"):
        network.download_pockets(
            "https://example.test/pockets.gz", tmp_path, offline=True
        )


def test_download_cli_works_offline_from_another_directory(remote, tmp_path):
    assert cli.main(remote["args"]) == 0
    result = subprocess.run(
        [
            sys.executable,
            str(Path(cli.__file__).resolve()),
            *remote["args"],
            "--offline",
            "--skip-homology",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


def test_refresh_recovers_invalid_pocket_manifest(remote, tmp_path):
    assert cli.main(remote["args"]) == 0
    manifest = sources.load_sources(tmp_path / "bundle" / sources.SOURCE_MANIFEST)
    pocket = Path(manifest["sources"]["pockets"]["path"])
    (pocket.parent / "download.json").write_text("broken JSON")
    restored = network.download_pockets(
        "https://example.test/pockets.tsv.gz", pocket.parent, refresh=True
    )
    assert (
        Path(restored["path"]).read_bytes() == remote["inputs"]["pockets"].read_bytes()
    )
    assert restored["sha256"]


def test_truncated_gzip_is_rejected_before_publication(tmp_path, monkeypatch):
    payload = gzip.compress(b"valid looking content")[:-4]
    monkeypatch.setattr(network, "urlopen", lambda request, timeout: Response(payload))
    with pytest.raises((EOFError, OSError)):
        network.download_pockets("https://example.test/pockets.gz", tmp_path, retries=0)
    assert not list(tmp_path.rglob(sources.POCKET_FILENAME))
    assert not list(tmp_path.rglob("download.json"))


def test_bad_source_manifest_has_a_clear_processing_error(tmp_path):
    path = tmp_path / "downloads.json"
    path.write_text(
        json.dumps(
            {"schema_version": sources.SOURCE_SCHEMA_VERSION, "sources": {"drugs": {}}}
        )
    )
    assert processor.main(["--sources", str(path), "--only", "drugs"]) == 1


def test_failed_refresh_cannot_silently_change_published_inputs(
    remote, tmp_path, monkeypatch
):
    assert cli.main(remote["args"]) == 0
    manifest = tmp_path / "bundle" / sources.SOURCE_MANIFEST
    previous = manifest.read_bytes()
    url = "https://example.test/credible_set/part.parquet"
    data = pd.read_parquet(io.BytesIO(remote["payloads"][url]))
    data.loc[0, "beta"] = 0.8
    buffer = io.BytesIO()
    data.to_parquet(buffer, index=False)
    remote["payloads"][url] = buffer.getvalue()

    def fail(*args, **kwargs):
        raise ValueError("provider failure")

    monkeypatch.setattr(cli, "download_pockets", fail)
    assert cli.main([*remote["args"], "--refresh"]) == 1
    assert manifest.read_bytes() == previous
    output = tmp_path / "reject-changed-inputs"
    assert (
        processor.main(
            ["--sources", str(manifest), "--only", "gwas", "--out", str(output)]
        )
        == 1
    )
    assert not output.exists()


def test_failed_homology_preserves_completed_bundle(remote, tmp_path, monkeypatch):
    assert cli.main(remote["args"]) == 0
    bundle = tmp_path / "bundle"
    before = {
        path.relative_to(bundle): path.read_bytes()
        for path in bundle.rglob("*")
        if path.is_file()
    }

    def fail(*args, **kwargs):
        raise ValueError("provider failure")

    monkeypatch.setattr(cli, "generate_homology", fail)
    assert cli.main([*remote["args"], "--refresh"]) == 1
    assert {
        path.relative_to(bundle): path.read_bytes()
        for path in bundle.rglob("*")
        if path.is_file()
    } == before


def test_skip_homology_removes_stale_table(remote, tmp_path):
    assert cli.main(remote["args"]) == 0
    bundle = tmp_path / "bundle"
    assert (bundle / cli.HOMOLOGY_FILENAME).is_file()
    assert cli.main([*remote["args"], "--offline", "--skip-homology"]) == 0
    assert not (bundle / cli.HOMOLOGY_FILENAME).exists()
    assert (
        "homology"
        not in sources.load_sources(bundle / sources.SOURCE_MANIFEST)["sources"]
    )


@pytest.mark.parametrize("flag", ["--offline", "--refresh", "--drugs-url"])
def test_processing_has_no_download_modes(flag):
    with pytest.raises(SystemExit):
        processor.main([flag])
