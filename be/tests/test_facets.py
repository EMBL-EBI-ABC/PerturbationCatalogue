"""Facet values returned by the search endpoint."""

import asyncio

import main


class FakeElasticsearch:
    """Return one bucket per cell line, honouring the requested terms size like Elasticsearch."""

    def __init__(self, cell_lines):
        self.cell_lines = cell_lines

    async def search(self, **kwargs):
        aggregations = {}
        for field, agg in kwargs["aggs"].items():
            values = self.cell_lines if field == "cell_line_labels" else []
            aggregations[field] = {
                "buckets": [
                    {"key": value, "doc_count": 1}
                    for value in values[: agg["terms"]["size"]]
                ]
            }
        return {
            "hits": {"hits": [], "total": {"value": len(self.cell_lines)}},
            "aggregations": aggregations,
        }


def test_dataset_search_returns_every_cell_line(monkeypatch):
    cell_lines = [f"cell line {i}" for i in range(1200)]
    monkeypatch.setitem(main.db_pools, "es", FakeElasticsearch(cell_lines))

    response = asyncio.run(
        main.perform_search(
            query=None, filters=None, page=1, size=10, search_mode="datasets"
        )
    )

    assert [f.value for f in response.facets.cell_lines_tested] == cell_lines
