"""Unit tests for dataset-mode search filters and facets.

These tests use a fake Elasticsearch client and need no database.
"""

import asyncio
import inspect
import os

import pytest

# main.py builds Settings() at import time, so it needs these to be set.
os.environ.setdefault("PG_HOST", "localhost")
os.environ.setdefault("PG_PORT", "5432")
os.environ.setdefault("PG_USER", "test")
os.environ.setdefault("PG_PASSWORD", "test")
os.environ.setdefault("PG_DB", "test")
os.environ.setdefault("ES_URL", "http://localhost:9200")
os.environ.setdefault("ES_USERNAME", "test")
os.environ.setdefault("ES_PASSWORD", "test")

import main  # noqa: E402


NEW_DATASET_FIELDS = [
    "library_perturbation_type_labels",
    "perturbation_type_labels",
    "method_name_labels",
    "readout_type_labels",
    "readout_dimensionality_labels",
    "readout_technology_labels",
]

DATASET_RESPONSE = {
    "hits": {
        "total": {"value": 1},
        "hits": [
            {
                "_source": {
                    "dataset_id": "test_dataset",
                    "method_name_labels": ["Perturb-seq"],
                    "readout_type_labels": ["Transcriptomic"],
                },
                "sort": [1.0, "test_dataset"],
            }
        ],
    },
    "aggregations": {
        "method_name_labels": {"buckets": [{"key": "perturb-seq", "doc_count": 12}]},
        "readout_type_labels": {
            "buckets": [{"key": "transcriptomic", "doc_count": 30}]
        },
    },
}


class FakeES:
    def __init__(self, response):
        self.response = response
        self.calls = []

    async def search(self, **kwargs):
        self.calls.append(kwargs)
        return self.response


@pytest.fixture
def fake_es(monkeypatch):
    es = FakeES(DATASET_RESPONSE)
    monkeypatch.setitem(main.db_pools, "es", es)
    return es


@pytest.mark.parametrize("field", NEW_DATASET_FIELDS)
def test_dataset_query_filters_on_new_fields(field):
    query = main.build_dataset_elasticsearch_query(None, {field: ["some value"]})

    assert query == {"bool": {"filter": [{"terms": {field: ["some value"]}}]}}


def test_dataset_query_ignores_unknown_field():
    query = main.build_dataset_elasticsearch_query(None, {"not_a_field": ["x"]})

    assert query == {"match_all": {}}


def test_parse_filters_splits_method_names():
    filters = main.parse_filters_from_params(
        method_name_labels="Perturb-seq, DMS-TileSeq"
    )

    assert filters == {"method_name_labels": ["Perturb-seq", "DMS-TileSeq"]}


def test_dataset_search_returns_new_facets(fake_es):
    response = asyncio.run(main.perform_search(None, None, 1, 6, "datasets"))

    for field in NEW_DATASET_FIELDS:
        assert field in fake_es.calls[0]["aggs"]
    assert response.facets.method_name_labels == [
        main.FacetValue(value="Perturb-seq", count=12)
    ]
    assert response.facets.readout_type_labels == [
        main.FacetValue(value="Transcriptomic", count=30)
    ]
    assert response.facets.readout_technology_labels == []


def test_get_search_passes_readout_filter(fake_es):
    # The endpoint is called directly, so every Query param needs a real value.
    args = {name: None for name in inspect.signature(main.search_get).parameters}
    args.update(
        search_mode="datasets", page=1, size=6, readout_type_labels="Transcriptomic"
    )

    asyncio.run(main.search_get(**args))

    assert fake_es.calls[0]["query"] == {
        "bool": {"filter": [{"terms": {"readout_type_labels": ["Transcriptomic"]}}]}
    }


def test_post_search_uses_dataset_index(fake_es):
    request = main.SearchRequest(
        search_mode="datasets", filters={"readout_type_labels": ["Transcriptomic"]}
    )

    asyncio.run(main.search_post(request))

    assert fake_es.calls[0]["index"] == main.ES_DATASET_SUMMARY
    assert fake_es.calls[0]["query"] == {
        "bool": {"filter": [{"terms": {"readout_type_labels": ["Transcriptomic"]}}]}
    }


def test_post_search_defaults_to_targets():
    assert main.SearchRequest().search_mode == "targets"
