"""Shared utilities for the Dash app"""

import requests
from typing import Dict, List, Any, Optional, Tuple
import json
from dash import html, dcc
import dash_bootstrap_components as dbc
import plotly.graph_objects as go
import plotly.express as px
import os
import time

# Backend API URL - can be set via environment variable for production
BACKEND_URL = os.getenv("PERTURBATION_CATALOGUE_BE", "http://localhost:8000")

if not BACKEND_URL:
    raise ValueError("PERTURBATION_CATALOGUE_BE environment variable is not set.")

# Facet fields to exclude from stats display
FACET_FIELDS = [
    "license",
    "data_modalities",
    "tissues_tested",
    "cell_types_tested",
    "cell_lines_tested",
    "sex_tested",
    "developmental_stages_tested",
    "diseases_tested",
]

# Facet fields for the datasets browse page. The backend remaps dataset facets to these
# canonical names. perturb_seq_reprocessed and the experiment design facets (method,
# perturbation type, readout type/dimensionality/technology) are dataset-only facets
# kept under their own names.
DATASET_FACET_FIELDS = [
    "perturb_seq_reprocessed",
    "license",
    "data_modalities",
    "method_name_labels",
    "perturbation_type_labels",
    "readout_type_labels",
    "readout_dimensionality_labels",
    "readout_technology_labels",
    "tissues_tested",
    "cell_types_tested",
    "cell_lines_tested",
    "sex_tested",
    "developmental_stages_tested",
    "diseases_tested",
]

# Designer color scheme
COLORS = {
    "primary": "#007B53",
    "secondary": "#193F90",
    "accent1": "#563D82",
    "accent2": "#3B6FB6",
    "gray": "#54585A",
    "dark_green": "#0A5032",
    "red": "#A6093D",
}

DATA_MODALITIES_COLOURS = {
    "Perturb-seq": COLORS["primary"],
    "CRISPR screen": COLORS["secondary"],
    "MAVE": COLORS["red"],
}

STRICT_GENE_FILTER_NOTE = (
    "Gene filters match exactly one canonical gene symbol or Ensembl Gene ID."
)


def reprocessed_badge(value: Any, class_name: str = "ms-2"):
    """Provenance badge for a dataset.

    ``value`` is a dataset's ``perturb_seq_reprocessed`` field. ``True`` (or the
    string ``"true"``) -> re-processed from raw data. Anything else -- ``False``,
    ``None``, or a missing field -- defaults to author-provided, so every dataset
    shows a badge regardless of modality.
    """
    is_reprocessed = value is True or (
        isinstance(value, str) and value.strip().lower() == "true"
    )
    if is_reprocessed:
        return dbc.Badge(
            [html.I(className="bi bi-stars me-1"), "Reprocessed"],
            color="success",
            pill=True,
            className=class_name,
        )
    return dbc.Badge(
        [html.I(className="bi bi-file-earmark-text me-1"), "Author-provided"],
        color="light",
        pill=True,
        className=class_name,
        style={"border": "1px solid #ced4da", "color": COLORS["gray"]},
    )


SUMMARY_CACHE_TTL = 60  # seconds

_summary_cache = {"data": None, "timestamp": 0.0}


# Store for search results to access when clicking View More
results_store = {}


def get_landing_page_summary(
    ttl: int = SUMMARY_CACHE_TTL,
) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    """Fetch and cache landing page summary from backend."""
    now = time.time()
    cached_summary = _summary_cache.get("data")
    if cached_summary is not None and now - _summary_cache.get("timestamp", 0.0) < ttl:
        return cached_summary, None

    try:
        response = requests.get(f"{BACKEND_URL}/summary", timeout=10)
        response.raise_for_status()
        summary = response.json()
        _summary_cache["data"] = summary
        _summary_cache["timestamp"] = now
        return summary, None
    except Exception as exc:
        error_message = f"Error fetching summary: {exc}"
        print(error_message)
        return None, error_message


def fetch_release() -> Optional[Dict[str, str]]:
    """Fetch the active release from the backend."""
    try:
        response = requests.get(f"{BACKEND_URL}/release", timeout=3)
        response.raise_for_status()
        release = response.json()
    except requests.exceptions.RequestException:
        return None
    if (
        isinstance(release, dict)
        and isinstance(release.get("version"), str)
        and release["version"]
        and isinstance(release.get("download_url"), str)
        and release["download_url"].startswith("https://")
    ):
        return release
    return None


# Helper function to fetch data from backend
def fetch_search_results(
    query: Optional[str] = None,
    filters: Optional[Dict[str, List[str]]] = None,
    page: int = 1,
    size: int = 6,
    search_mode: str = "targets",
    search_after: Optional[List[Any]] = None,
) -> Dict[str, Any]:
    """Fetch search results from backend API"""
    try:
        params = {"page": page, "size": size, "search_mode": search_mode}

        if query:
            params["query"] = query

        if filters:
            for field, values in filters.items():
                if values:
                    params[field] = ",".join(values)

        if search_after is not None:
            params["search_after"] = json.dumps(search_after)

        response = requests.get(f"{BACKEND_URL}/search", params=params, timeout=10)
        response.raise_for_status()
        return response.json()
    except Exception as e:
        print(f"Error fetching data: {e}")
        return {
            "total": 0,
            "page": 1,
            "size": size,
            "total_pages": 0,
            "results": [],
            "facets": {},
            "search_after": None,
        }


def fetch_target_identity(ensembl_gene_id: str) -> Dict[str, Any]:
    """Return the exact target record for an Ensembl gene ID."""
    try:
        response = requests.get(
            f"{BACKEND_URL}/v1/target/{ensembl_gene_id}", timeout=10
        )
        response.raise_for_status()
        return response.json()
    except Exception as exc:
        print(f"Error fetching target {ensembl_gene_id}: {exc}")
        return {}


def fetch_all_search_results(
    query: Optional[str] = None,
    filters: Optional[Dict[str, List[str]]] = None,
    page_size: int = 100,
    search_mode: str = "targets",
) -> List[Dict[str, Any]]:
    """Fetch all search results using cursor-based pagination.

    Uses search_after cursors to paginate beyond the 10k ES limit.

    Args:
        query: Search query string
        filters: Filter dictionary
        page_size: Number of results per page (max 100)
        search_mode: Search mode ('targets' or 'datasets')

    Returns:
        List of all result records
    """
    all_results = []
    cursor = None
    page = 1

    while True:
        data = fetch_search_results(
            query=query,
            filters=filters,
            page=page,
            size=page_size,
            search_mode=search_mode,
            search_after=cursor,
        )
        results = data.get("results", [])
        all_results.extend(results)

        cursor = data.get("search_after")
        total_pages = data.get("total_pages", 1)
        if not results or cursor is None or page >= total_pages:
            break
        page += 1

    return all_results


def fetch_modality_datasets(
    modality: str,
    filters: Optional[Dict[str, Any]] = None,
    dataset_limit: int = 4,
    dataset_offset: int = 0,
    rows_per_dataset_limit: Optional[int] = 5,
    sort: Optional[str] = None,
) -> Dict[str, Any]:
    """Call /v1/{modality}/search with the provided filters."""
    try:
        params: Dict[str, Any] = {
            "dataset_limit": dataset_limit,
            "dataset_offset": dataset_offset,
        }
        # Only add rows_per_dataset_limit if it's not None (MAVE doesn't use it)
        if rows_per_dataset_limit is not None:
            params["rows_per_dataset_limit"] = rows_per_dataset_limit
        if sort:
            params["sort"] = sort

        if filters:
            for key, value in filters.items():
                if value is None:
                    continue
                params[key] = value

        response = requests.get(
            f"{BACKEND_URL}/v1/{modality}/search", params=params, timeout=30
        )
        response.raise_for_status()
        return response.json()
    except Exception as exc:
        error_message = f"Error fetching {modality} datasets: {exc}"
        print(error_message)
        return {"datasets": [], "error": error_message}


def fetch_dataset_rows(
    modality: str,
    dataset_id: str,
    filters: Optional[Dict[str, Any]] = None,
    limit: Optional[int] = 5,
    offset: Optional[int] = 0,
    sort: Optional[str] = None,
) -> Dict[str, Any]:
    """Call /v1/{modality}/{dataset_id}/search to fetch more rows."""
    try:
        params: Dict[str, Any] = {}
        # Only add limit and offset if they're not None (MAVE doesn't use them)
        if limit is not None:
            params["limit"] = limit
        if offset is not None:
            params["offset"] = offset
        if sort:
            params["sort"] = sort

        if filters:
            for key, value in filters.items():
                if value is None:
                    continue
                params[key] = value

        response = requests.get(
            f"{BACKEND_URL}/v1/{modality}/{dataset_id}/search",
            params=params,
            timeout=30,
        )
        response.raise_for_status()
        return response.json()
    except Exception as exc:
        error_message = (
            f"Error fetching dataset {dataset_id} for modality {modality}: {exc}"
        )
        print(error_message)
        return {"results": [], "error": error_message, "total_rows_count": 0}


def fetch_dataset(dataset_id: str) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    """Fetch dataset metadata from backend API."""
    try:
        response = requests.get(
            f"{BACKEND_URL}/dataset/{dataset_id}",
            timeout=10,
        )
        response.raise_for_status()
        return response.json(), None
    except Exception as exc:
        error_message = f"Error fetching dataset {dataset_id}: {exc}"
        print(error_message)
        return None, error_message


def fetch_perturb_seq_gsea(
    dataset_id: str,
    perturbation_gene_name: Optional[str] = None,
) -> Dict[str, Any]:
    """Fetch GSEA results for a perturbed target in a dataset."""
    try:
        params = {"dataset_id": dataset_id}
        if perturbation_gene_name:
            params["perturbation_gene_name"] = perturbation_gene_name
        response = requests.get(
            f"{BACKEND_URL}/v1/perturb-seq-gsea",
            params=params,
            timeout=30,
        )
        response.raise_for_status()
        return {"results": response.json(), "error": None}
    except Exception as exc:
        target = perturbation_gene_name or "target"
        error_message = f"Error fetching GSEA data for {target}: {exc}"
        print(error_message)
        return {"results": [], "error": error_message}


def fetch_dataset_gsea(dataset_id: str, limit: int, offset: int) -> Dict[str, Any]:
    """Fetch one page of GSEA results for a dataset."""
    try:
        response = requests.get(
            f"{BACKEND_URL}/v1/perturb-seq/{dataset_id}/gsea",
            params={"limit": limit, "offset": offset},
            timeout=30,
        )
        response.raise_for_status()
        return {**response.json(), "error": None}
    except Exception as exc:
        error_message = f"Error fetching GSEA data for dataset {dataset_id}: {exc}"
        print(error_message)
        return {
            "results": [],
            "total_rows_count": 0,
            "error": error_message,
        }


# Helper function to format value for display
def format_value(value: Any) -> str:
    """Format a value for display"""
    if isinstance(value, list):
        return ", ".join(str(v) for v in value) if value else "N/A"
    elif isinstance(value, dict):
        return json.dumps(value, indent=2)
    elif value is None:
        return "N/A"
    else:
        return str(value)


# Helper function to format number
def format_number(num):
    """Format number for display"""
    if isinstance(num, (int, float)):
        if abs(num) < 0.001:
            return f"{num:.2e}"
        elif abs(num) < 1:
            return f"{num:.4f}"
        else:
            return f"{num:.2f}"
    return str(num) if num is not None else "N/A"
