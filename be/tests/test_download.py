"""Local integration tests for streamed dataset downloads."""

import asyncio

import data_query
import pytest
from starlette.requests import Request


DATASET_ID = "replogle_2022_rpe1_essential_normalized"


def test_dataset_order_clause_is_total():
    order = data_query._build_order_by_clause(
        "perturb-seq",
        "effect_padj:asc,effect_gene_ensg:asc",
        data_query.get_api_to_db_mapping("perturb-seq"),
    )

    assert order == (
        "ORDER BY padj ASC, effect_gene_ensg ASC, "
        "perturbed_target_ensg ASC, ctid ASC"
    )


def test_download_streams_csv_from_postgres(run_with_dev_db):
    async def download():
        response = await data_query.download_dataset_data(
            "perturb-seq",
            DATASET_ID,
            Request({"type": "http", "query_string": b""}),
            limit=3,
            offset=0,
        )
        chunks = []
        async for chunk in response.body_iterator:
            chunks.append(chunk)
        return b"".join(chunks)

    content = run_with_dev_db(download)
    lines = content.decode().splitlines()

    assert lines[0] == (
        "Perturbed Target ENSG,Perturbed Target Name,Effect Gene ENSG,"
        "Effect Gene Name,Log2FC,Padj,Score Name,Score Value,Cell Type"
    )
    assert {tuple(line.split(",")[:4]) for line in lines[1:]} == {
        ("ENSG00000072506", "HSD17B10", "ENSG00000198712", "MT-CO2"),
        ("ENSG00000072506", "HSD17B10", "ENSG00000198727", "MT-CYB"),
        ("ENSG00000072506", "HSD17B10", "ENSG00000198804", "MT-CO1"),
    }
    assert all(line.split(",")[6] for line in lines[1:])
    assert len(lines) == 4


def test_download_without_limit_builds_unbounded_query(run_with_dev_db):
    async def prepare():
        return await data_query._search_dataset_impl(
            "perturb-seq",
            DATASET_ID,
            {"limit": None, "offset": 0},
            return_query=True,
        )

    query, _, _ = run_with_dev_db(prepare)
    assert "LIMIT" not in query


def test_stream_failure_propagates_without_successful_completion(monkeypatch):
    class Context:
        async def __aenter__(self):
            return self

        async def __aexit__(self, *_):
            return False

    class BrokenConnection:
        def transaction(self):
            return Context()

        async def cursor(self, *_args, **_kwargs):
            yield {"perturbed_target_ensg": "ENSG1"}
            raise RuntimeError("database connection lost")

    class BrokenPool:
        def acquire(self):
            class Acquire(Context):
                async def __aenter__(self):
                    return BrokenConnection()

            return Acquire()

    monkeypatch.setitem(data_query.db_pools, "pg", BrokenPool())

    async def no_gene_symbols():
        return {}

    monkeypatch.setattr(data_query, "_fetch_all_gene_symbols", no_gene_symbols)

    async def consume():
        stream = data_query._stream_dataset_csv(
            "SELECT 1",
            [],
            data_query.get_api_to_db_mapping("perturb-seq"),
            "perturb-seq",
        )
        assert (await anext(stream)).startswith(b"Perturbed Target ENSG")
        with pytest.raises(RuntimeError, match="database connection lost"):
            await anext(stream)

    asyncio.run(consume())


@pytest.mark.parametrize("use_inventory", [False, True])
def test_full_release_download_redirects_to_ftp(
    release_version, monkeypatch, tmp_path, use_inventory
):
    if use_inventory:
        inventory = tmp_path / "release.txt"
        inventory.write_text("2026.11\nmave/urn:mavedb:00000105-a-1.parquet\n")
        monkeypatch.setenv("RELEASE_ARTIFACT_INVENTORY", str(inventory))

    async def download():
        return await data_query.download_dataset_data(
            "mave",
            "urn:mavedb:00000105-a-1",
            Request({"type": "http", "query_string": b"format=parquet"}),
            download_format="parquet",
        )

    response = asyncio.run(download())
    url = (
        "https://ftp.ebi.ac.uk/pub/databases/PerturbationCatalogue/releases/"
        "2026.11/mave/urn%3Amavedb%3A00000105-a-1.parquet"
    )
    assert response.status_code == 307
    assert response.headers["location"] == url
    assert data_query.get_release() == {
        "version": "2026.11",
        "download_url": url.split("mave/", 1)[0],
    }


def test_release_download_requires_a_version(monkeypatch):
    monkeypatch.delenv("RELEASE_VERSION_PREFIX", raising=False)
    assert data_query.get_release() == {"version": None, "download_url": None}
    with pytest.raises(data_query.HTTPException) as error:
        data_query._release_download_url("perturb-seq", DATASET_ID, "parquet")
    assert error.value.status_code == 503


@pytest.mark.parametrize("download_format", ["h5ad", "filtered.h5ad"])
def test_h5ad_downloads_redirect_and_reject_filters_and_other_modalities(
    release_version, download_format
):
    def download(modality="perturb-seq", query=""):
        return asyncio.run(
            data_query.download_dataset_data(
                modality,
                DATASET_ID,
                Request({"type": "http", "query_string": query.encode()}),
                download_format=download_format,
            )
        )

    response = download()
    assert response.status_code == 307
    assert response.headers["location"].endswith(
        f"/2026.11/perturb-seq/{DATASET_ID}.{download_format}"
    )

    for modality, query in [
        ("mave", ""),
        ("crispr-screen", ""),
        ("perturb-seq", "effect_padj=0.05"),
        ("perturb-seq", "limit=10"),
    ]:
        with pytest.raises(data_query.HTTPException) as error:
            download(modality, query)
        assert error.value.status_code == 400


@pytest.mark.parametrize(
    ("inventory_version", "api_status"), [("2026.11", 404), ("2026.10", 503)]
)
def test_release_download_reports_inventory_errors(
    release_version, monkeypatch, tmp_path, inventory_version, api_status
):
    inventory = tmp_path / "release.txt"
    inventory.write_text(f"{inventory_version}\nperturb-seq/{DATASET_ID}.parquet\n")
    monkeypatch.setenv("RELEASE_ARTIFACT_INVENTORY", str(inventory))
    with pytest.raises(data_query.HTTPException) as error:
        data_query._release_download_url("perturb-seq", DATASET_ID, "h5ad")
    assert error.value.status_code == api_status
