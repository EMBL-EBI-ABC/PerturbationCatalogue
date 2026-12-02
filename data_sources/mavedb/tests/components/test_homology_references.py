"""Exercise cached reference acquisition and the R-compatible Parquet join."""

from __future__ import annotations

import io
import json
import shutil
import subprocess
import sys
from pathlib import Path
from urllib.error import HTTPError, URLError

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from data_sources.mavedb.analysis import _ensembl_homology as homology
from data_sources.mavedb.analysis import _reference_downloads as downloads
from data_sources.mavedb.analysis._ensembl_homology import (
    _ensembl_url,
    _flatten_homology,
    _homology_queries,
    generate_homology,
)
from data_sources.mavedb.analysis._reference_io import file_record, write_json
from data_sources.mavedb.analysis._reference_sources import (
    SOURCE_SCHEMA_VERSION,
    load_id_map,
    load_sources,
)
from data_sources.mavedb.analysis._variant_data import (
    CLINVAR_COLUMNS,
    coding_index,
    generate_clinvar,
)
from data_sources.mavedb.analysis._mave_homology import build_homology_key

ROOT = Path(__file__).resolve().parents[2]
ANALYZE = ROOT / "analysis" / "mave_homology.py"


class Response(io.BytesIO):
    def __init__(self, body: bytes, length: int | None = None) -> None:
        super().__init__(body)
        self.headers = {"Content-Length": str(len(body) if length is None else length)}


def payload(reverse: bool = False) -> dict:
    human = {
        "id": "E1",
        "species": "homo_sapiens",
        "align_seq": "AC-D",
        "perc_id": 75,
        "perc_pos": 80,
    }
    mouse = {
        "id": "E2",
        "species": "mus_musculus",
        "align_seq": "A-CD",
        "perc_id": 75,
        "perc_pos": 80,
    }
    return {
        "data": [
            {
                "homologies": [
                    {
                        "taxonomy_level": "Mammalia",
                        "type": "ortholog_one2one",
                        "source": mouse if reverse else human,
                        "target": human if reverse else mouse,
                    }
                ]
            }
        ]
    }


@pytest.fixture
def reference_inputs(tmp_path: Path) -> dict[str, Path]:
    meta = tmp_path / "metadata.tsv"
    pd.DataFrame(
        {
            "dataset_id": ["urn:mavedb:a", "urn:mavedb:b"],
            "experiment_id": ["urn:mavedb:experiment:a", "urn:mavedb:experiment:b"],
            "experiment_set_id": [
                "urn:mavedb:experiment_set:a",
                "urn:mavedb:experiment_set:b",
            ],
            "identifier_uniprot": ["P1", "P2"],
            "target_name": ["A", "B"],
            "organism": ["Homo sapiens", "Mus musculus"],
            "meta_study": [False, False],
            "primary_analysis": ["maves", "maves"],
            "offset_uniprot": [0, 0],
        }
    ).to_csv(meta, sep="\t", index=False)
    mapping = tmp_path / "mapping.tsv"
    pd.DataFrame({"From": ["P1", "P2"], "To": ["E1.4", "E2.3"]}).to_csv(
        mapping, sep="\t", index=False
    )
    coding = tmp_path / "coding.parquet"
    pq.write_table(
        pa.Table.from_pylist(
            [
                {
                    "targetId": "E1",
                    "variantId": "v1",
                    "uniprotAccessions": ["P1", "P1ALT"],
                    "aminoAcidPosition": 1,
                    "referenceAminoAcid": "A",
                    "alternateAminoAcid": "G",
                },
                {
                    "targetId": "E1",
                    "variantId": "v1",
                    "uniprotAccessions": ["P1"],
                    "aminoAcidPosition": 1,
                    "referenceAminoAcid": "A",
                    "alternateAminoAcid": "G",
                },
                {
                    "targetId": "E2",
                    "variantId": "v2",
                    "uniprotAccessions": ["P2"],
                    "aminoAcidPosition": 2,
                    "referenceAminoAcid": "C",
                    "alternateAminoAcid": "T",
                },
                {
                    "targetId": "E9",
                    "variantId": "excluded",
                    "uniprotAccessions": ["P9"],
                    "aminoAcidPosition": 1,
                    "referenceAminoAcid": "A",
                    "alternateAminoAcid": "G",
                },
            ]
        ),
        coding,
    )
    evidence = tmp_path / "evidence.parquet"
    pq.write_table(
        pa.Table.from_pylist(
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
            ]
        ),
        evidence,
    )
    cache = tmp_path / "cache"
    for species, gene, reverse in (
        ("homo_sapiens", "E1", False),
        ("mus_musculus", "E2", True),
    ):
        url = _ensembl_url("https://rest.ensembl.org", species, gene)
        write_json(
            downloads.json_cache_path(cache, url),
            {"url": url, "payload": payload(reverse)},
        )
    return {
        "meta": meta,
        "map": mapping,
        "coding": coding,
        "evidence": evidence,
        "cache": cache,
    }


def test_homology_mapping_preserves_endpoints_and_ungapped_coordinates(
    reference_inputs: dict[str, Path],
) -> None:
    mapping = load_id_map(reference_inputs["map"])
    assert mapping.To.tolist() == ["E1", "E2"]
    queries = _homology_queries(reference_inputs["meta"], mapping)
    assert list(queries.itertuples(index=False, name=None)) == [
        ("E1", "homo_sapiens"),
        ("E2", "mus_musculus"),
    ]
    flat = pd.DataFrame(_flatten_homology(payload()))
    key = build_homology_key(flat, mapping)
    assert key.target_uniprot.eq("P2").all()
    assert key.source_uniprot.eq("P1").all()
    assert key.target_position.iloc[0] == 1
    assert pd.isna(key.target_position.iloc[1])
    assert key.source_position.iloc[1] == 2
    assert pd.isna(key.source_position.iloc[2])
    invalid = payload()
    invalid["data"][0]["homologies"][0]["target"]["align_seq"] = "A"
    with pytest.raises(ValueError, match="equal-length"):
        _flatten_homology(invalid)


def test_generate_homology_reads_and_plans_metadata_once(
    tmp_path: Path,
    reference_inputs: dict[str, Path],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    mapping = load_id_map(reference_inputs["map"])
    original_read_metadata = homology.read_metadata
    original_plan_queries = homology._homology_queries
    read_count = 0
    plan_count = 0

    def read_metadata(path: Path) -> pd.DataFrame:
        nonlocal read_count
        read_count += 1
        return original_read_metadata(path)

    def plan_queries(path: Path, id_map: pd.DataFrame) -> pd.DataFrame:
        nonlocal plan_count
        plan_count += 1
        return original_plan_queries(path, id_map)

    monkeypatch.setattr(homology, "read_metadata", read_metadata)
    monkeypatch.setattr(homology, "_homology_queries", plan_queries)
    monkeypatch.setattr(homology, "cached_json", lambda *_args, **_kwargs: payload())

    result = generate_homology(
        reference_inputs["meta"],
        mapping,
        reference_inputs["cache"],
        tmp_path / "homology.tsv",
        interval=0,
    )

    assert read_count == 1
    assert plan_count == 1
    assert result["queries"] == 2
    assert result["complete"] is True


def test_id_map_returns_only_canonical_columns_and_preserves_duplicate_pairs(
    tmp_path: Path,
) -> None:
    path = tmp_path / "mapping.tsv"
    pd.DataFrame(
        {
            "uniprot_id": ["P1", "P1", "P2"],
            "ensembl_id": ["E1.4", "E1.4", "E2.3"],
            "ignored": [1, 2, 3],
        }
    ).to_csv(path, sep="\t", index=False)

    mapping = load_id_map(path)

    assert list(mapping.columns) == ["From", "To"]
    assert mapping.values.tolist() == [["P1", "E1"], ["P1", "E1"], ["P2", "E2"]]


def test_legacy_source_manifest_explains_how_to_regenerate(tmp_path: Path) -> None:
    path = tmp_path / "downloads.json"
    write_json(path, {"schema_version": 1, "sources": {}})

    with pytest.raises(
        ValueError, match="regenerate it with scripts/download_reference_data.py"
    ):
        load_sources(path)


@pytest.mark.parametrize("taxonomy_present", [False, True])
def test_alternate_allele_alignment_allows_absent_or_null_taxonomy(
    reference_inputs: dict[str, Path],
    taxonomy_present: bool,
) -> None:
    response = payload()
    homology = response["data"][0]["homologies"][0]
    homology["type"] = "alt_allele"
    if taxonomy_present:
        homology["taxonomy_level"] = None
    else:
        del homology["taxonomy_level"]
    flattened = _flatten_homology(response)
    assert flattened[0]["taxonomy_level"] is None
    assert flattened[0]["source_align_seq"] == "AC-D"
    assert flattened[0]["target_align_seq"] == "A-CD"
    key = build_homology_key(
        pd.DataFrame(flattened), load_id_map(reference_inputs["map"])
    )
    assert len(key) == 4
    assert key.taxonomy_level.isna().all()
    assert key.type.eq("alt_allele").all()


@pytest.mark.parametrize("field", ["id", "align_seq", "species", "perc_id"])
def test_missing_required_homology_field_names_the_field_and_endpoints(
    field: str,
) -> None:
    response = payload()
    del response["data"][0]["homologies"][0]["target"][field]
    with pytest.raises(ValueError, match=f"target_{field}") as error:
        _flatten_homology(response)
    assert "E1" in str(error.value)
    if field != "id":
        assert "E2" in str(error.value)


def test_clinvar_join_explodes_lists_preserves_duplicates_and_left_join(
    tmp_path: Path,
    reference_inputs: dict[str, Path],
) -> None:
    output = tmp_path / "clinvar.tsv"
    mapping = load_id_map(reference_inputs["map"])
    with coding_index(
        reference_inputs["coding"],
        tmp_path,
        batch_size=1,
        genes=mapping["To"].tolist(),
    ) as connection:
        stats = generate_clinvar(
            reference_inputs["evidence"],
            connection,
            mapping,
            output,
            batch_size=1,
        )
    frame = pd.read_csv(output, sep="\t")
    assert list(frame.columns) == list(CLINVAR_COLUMNS)
    assert stats == {"coding_rows": 4, "evidence_rows": 4, "rows": 8}
    matching = frame.loc[frame.variantId.eq("v1")]
    assert len(matching) == 6
    assert matching.uniprotAccessions.eq("P1").sum() == 4
    assert set(matching.clinicalSignificances) == {"pathogenic", "likely pathogenic"}
    assert matching.variantEffect.map(json.loads).iloc[0] == {"score": 0.2}
    assert frame.loc[frame.variantId.eq("unmatched"), "uniprotAccessions"].isna().all()
    assert not frame.variantId.isin(["empty", "excluded"]).any()


def test_cached_json_retries_rate_limit_then_supports_offline(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls = []
    url = "https://example.test/homology"

    def open_response(request, timeout):
        calls.append(request.full_url)
        if len(calls) == 1:
            raise HTTPError(url, 429, "retry", {"Retry-After": "0"}, None)
        return Response(json.dumps(payload()).encode())

    monkeypatch.setattr(downloads, "urlopen", open_response)
    monkeypatch.setattr(downloads.time, "sleep", lambda seconds: None)
    options = {
        "offline": False,
        "refresh": False,
        "timeout": 1,
        "retries": 1,
        "interval": 0,
    }
    assert downloads.cached_json(url, tmp_path, **options) == payload()
    options["offline"] = True
    assert downloads.cached_json(url, tmp_path, **options) == payload()
    assert len(calls) == 2
    with pytest.raises(FileNotFoundError, match="No cached"):
        downloads.cached_json(url + "/absent", tmp_path, **options)


def test_legacy_cached_bad_request_identifies_the_failing_url(tmp_path: Path) -> None:
    url = _ensembl_url("https://rest.ensembl.org", "mola_mola", "ENSMMOG00000004262")
    write_json(
        downloads.json_cache_path(tmp_path, url),
        {
            "url": url,
            "http_status": 400,
            "reason": "Bad Request",
        },
    )
    with pytest.raises(HTTPError, match="mola_mola") as error:
        downloads.cached_json(
            url, tmp_path, offline=True, refresh=False, timeout=1, retries=0, interval=0
        )
    assert "ENSMMOG00000004262" in str(error.value)


def test_bad_request_preserves_provider_body_for_online_and_offline_diagnostics(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    url = _ensembl_url("https://rest.ensembl.org", "mola_mola", "ENSMMOG00000004262")
    body = json.dumps({"error": "Species mola_mola is not available"}).encode()
    calls = []

    def unavailable(request, timeout):
        calls.append(request.full_url)
        raise HTTPError(request.full_url, 400, "Bad Request", {}, io.BytesIO(body))

    monkeypatch.setattr(downloads, "urlopen", unavailable)
    for offline in (False, True):
        with pytest.raises(
            HTTPError, match="Species mola_mola is not available"
        ) as error:
            downloads.cached_json(
                url,
                tmp_path,
                offline=offline,
                refresh=False,
                timeout=1,
                retries=0,
                interval=0,
            )
        assert url in str(error.value)
    assert calls == [url]
    entry = json.loads(downloads.json_cache_path(tmp_path, url).read_text())
    assert (
        json.loads(entry["error_body"])["error"] == "Species mola_mola is not available"
    )


@pytest.mark.parametrize("status", [400, 404])
def test_missing_ensembl_gene_is_strict_by_default_and_auditable_offline(
    tmp_path: Path,
    reference_inputs: dict[str, Path],
    monkeypatch: pytest.MonkeyPatch,
    status: int,
) -> None:
    source = reference_inputs
    url = _ensembl_url("https://rest.ensembl.org", "homo_sapiens", "E1")
    downloads.json_cache_path(source["cache"], url).unlink()
    calls = []

    def unavailable(request, timeout):
        calls.append(request.full_url)
        raise HTTPError(request.full_url, status, "Gene unavailable", {}, None)

    monkeypatch.setattr(downloads, "urlopen", unavailable)
    mapping = load_id_map(source["map"])
    with pytest.raises(HTTPError) as rejected:
        generate_homology(
            source["meta"],
            mapping,
            source["cache"],
            tmp_path / "strict.tsv",
            interval=0,
            retries=0,
        )
    assert "E1" in str(rejected.value)
    assert "--allow-missing-homology" in str(rejected.value)
    stats = generate_homology(
        source["meta"],
        mapping,
        source["cache"],
        tmp_path / "permitted.tsv",
        offline=True,
        allow_missing=True,
    )
    assert stats["rows"] == 1
    skipped = stats["skipped"][0]
    assert {key: skipped[key] for key in ("gene", "species", "http_status")} == {
        "gene": "E1",
        "species": "homo_sapiens",
        "http_status": status,
    }
    assert skipped["url"] == url
    assert "Gene unavailable" in skipped["error"]
    assert calls == [url]
    second_url = _ensembl_url("https://rest.ensembl.org", "mus_musculus", "E2")
    write_json(
        downloads.json_cache_path(source["cache"], second_url),
        {"url": second_url, "http_status": 404, "reason": "Unavailable"},
    )
    with pytest.raises(ValueError, match="Every Ensembl query"):
        generate_homology(
            source["meta"],
            mapping,
            source["cache"],
            tmp_path / "all-missing.tsv",
            offline=True,
            allow_missing=True,
        )


def test_download_resumes_without_publishing_an_incomplete_offline_dataset(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    sink = pa.BufferOutputStream()
    pq.write_table(pa.table({"value": [1, 2]}), sink)
    parquet = sink.getvalue().to_pybytes()
    base = "https://example.test/dataset/"
    calls = []
    fail = True

    def open_response(request, timeout):
        url = request.full_url
        calls.append(url)
        if url == base:
            return Response(
                b'<a href="part1.parquet">1</a><a href="part2.parquet">2</a>'
            )
        if url.endswith("part2.parquet") and fail:
            raise URLError("Interrupted")
        return Response(parquet)

    monkeypatch.setattr(downloads, "urlopen", open_response)
    with pytest.raises(URLError):
        downloads.download_dataset(base, tmp_path, retries=0)
    with pytest.raises(FileNotFoundError, match="Missing or invalid"):
        downloads.download_dataset(base, tmp_path, offline=True)
    fail = False
    result = downloads.download_dataset(base, tmp_path, retries=0)
    assert len(result["files"]) == 2
    paths = [Path(item["path"]) for item in result["files"]]
    assert calls.count(base + "part1.parquet") == 1
    assert calls.count(base + "part2.parquet") == 2
    assert downloads.download_dataset(base, tmp_path, offline=True) == result


def test_download_rejects_short_files_and_external_listing_links(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    base = "https://example.test/files/"
    links = downloads.parquet_links(
        base,
        b'<a href="../parent.parquet">bad</a><a href="https://other.test/x.parquet">bad</a><a href="%2Fescape.parquet">bad</a><a href="part.parquet">good</a>',
    )
    assert links == {"part.parquet": base + "part.parquet"}

    def open_response(request, timeout):
        if request.full_url == base:
            return Response(b'<a href="part.parquet">file</a>')
        return Response(b"short", length=100)

    monkeypatch.setattr(downloads, "urlopen", open_response)
    with pytest.raises(OSError, match="Incomplete download"):
        downloads.download_dataset(base, tmp_path, retries=0)
    assert not list(tmp_path.rglob("*.part"))
    assert not list(tmp_path.rglob("*.parquet"))


def test_download_redownloads_same_size_parquet_with_changed_hash(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def parquet_bytes(values: list[str]) -> bytes:
        sink = pa.BufferOutputStream()
        pq.write_table(pa.table({"value": values}), sink)
        return sink.getvalue().to_pybytes()

    original = parquet_bytes(["aa", "bb"])
    changed = parquet_bytes(["cc", "dd"])
    assert len(original) == len(changed)
    base = "https://example.test/hash-check/"
    requests: list[str] = []

    def open_response(request, timeout):
        requests.append(request.full_url)
        if request.full_url == base:
            return Response(b'<a href="part.parquet">file</a>')
        return Response(original)

    monkeypatch.setattr(downloads, "urlopen", open_response)
    result = downloads.download_dataset(base, tmp_path, retries=0)
    file_path = Path(result["files"][0]["path"])
    assert result["files"][0]["bytes"] == len(original)
    assert len(result["files"][0]["sha256"]) == 64
    file_path.write_bytes(changed)
    with pytest.raises(FileNotFoundError, match="Missing or invalid"):
        downloads.download_dataset(base, tmp_path, offline=True)

    assert downloads.download_dataset(base, tmp_path, retries=0) == result
    assert requests.count(base + "part.parquet") == 2


def test_generated_references_work_with_analysis_from_another_cwd(
    tmp_path: Path,
    reference_inputs: dict[str, Path],
) -> None:
    source = reference_inputs
    # Replay the shape seen in real alt_allele responses, through TSV export
    # and the downstream parser rather than only the flattening helper.
    url = _ensembl_url("https://rest.ensembl.org", "homo_sapiens", "E1")
    cached_path = downloads.json_cache_path(source["cache"], url)
    entry = json.loads(cached_path.read_text())
    homology = entry["payload"]["data"][0]["homologies"][0]
    homology["type"] = "alt_allele"
    del homology["taxonomy_level"]
    write_json(cached_path, entry)
    output = tmp_path / "references"
    output.mkdir()
    mapping = load_id_map(source["map"])
    mapping_path = output / "mavedb_uniprot_to_ensembl.tsv"
    mapping.to_csv(mapping_path, sep="\t", index=False)
    homology_path = output / "homology.tsv"
    generate_homology(
        source["meta"], mapping, source["cache"], homology_path, offline=True
    )
    clinvar_path = output / "mave_clinvar_variants.tsv"
    with coding_index(
        source["coding"],
        tmp_path,
        batch_size=1,
        genes=mapping["To"].tolist(),
    ) as connection:
        generate_clinvar(
            source["evidence"], connection, mapping, clinvar_path, batch_size=1
        )
    bundled_meta = output / "metadata.tsv"
    shutil.copyfile(source["meta"], bundled_meta)

    def record(path):
        return file_record(path) | {"path": path.relative_to(output).as_posix()}

    manifest = {
        "schema_version": SOURCE_SCHEMA_VERSION,
        "sources": {
            "homology": record(homology_path),
            "id_map": record(mapping_path),
            "metadata": record(bundled_meta),
        },
    }
    write_json(output / "downloads.json", manifest)
    exported_homology = pd.read_csv(output / "homology.tsv", sep="\t")
    assert exported_homology.shape[0] == 2
    assert (
        exported_homology.loc[exported_homology.type.eq("alt_allele"), "taxonomy_level"]
        .isna()
        .all()
    )
    gmm = tmp_path / "gmm"
    gmm.mkdir()
    pd.DataFrame(
        {
            "score_urn": ["urn:mavedb:a", "urn:mavedb:b"],
            "hgvs_pro": ["p.Ala1Gly", "p.Ala1Gly"],
            "w": [0.2, 0.3],
            "top_model": [True, True],
            "model": ["neut", "neut"],
        }
    ).to_csv(gmm / "score0.tsv", sep="\t", index=False)
    pd.DataFrame(
        {
            "score_urn": ["urn:mavedb:a", "urn:mavedb:b"],
            "sigma_neut": [0.1, 0.1],
            "top_model": [True, True],
            "model": ["neut", "neut"],
        }
    ).to_csv(gmm / "fitted_params0.tsv", sep="\t", index=False)
    result = subprocess.run(
        [
            sys.executable,
            str(ANALYZE),
            "--gmm-dir",
            str(gmm),
            "--metadata",
            str(source["meta"]),
            "--sources",
            str(output / "downloads.json"),
            "--clinvar",
            str(clinvar_path),
            "--out",
            str(tmp_path / "analysis"),
            "--no-plots",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "analysis" / "clinvar_summary.tsv").is_file()
