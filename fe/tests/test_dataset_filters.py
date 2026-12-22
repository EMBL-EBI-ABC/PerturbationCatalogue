"""Run with the frontend environment: python -m unittest discover -s tests."""

import sys
import unittest
from pathlib import Path

import dash
import dash_bootstrap_components as dbc

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
app = dash.Dash(__name__, use_pages=True, pages_folder="")
from components.search_table import build_filter_controls
from utils import DATASET_FACET_FIELDS

FACETS = {
    "data_modalities": [{"value": "Perturb-seq", "count": 15}],
    "method_name_labels": [
        {"value": "Perturb-seq", "count": 15},
        {"value": "proliferation CRISPR screen", "count": 5},
    ],
    "perturbation_type_labels": [
        {"value": "CRISPRi", "count": 12},
        {"value": "CRISPRn", "count": 8},
    ],
    "readout_type_labels": [
        {"value": "transcriptomic", "count": 15},
        {"value": "phenotypic", "count": 5},
    ],
    "readout_dimensionality_labels": [
        {"value": "high-dimensional assay", "count": 15},
        {"value": "single-dimensional assay", "count": 5},
    ],
    "readout_technology_labels": [
        {"value": "single-cell rna-seq", "count": 15},
        {"value": "population growth assay", "count": 5},
    ],
    "tissues_tested": [{"value": "blood", "count": 3}],
}


def walk(component):
    """Return the component and everything inside it as a flat list."""
    found = [component]
    children = getattr(component, "children", None)
    if not isinstance(children, (list, tuple)):
        children = [children]
    for child in children:
        if child is not None and not isinstance(child, str):
            found.extend(walk(child))
    return found


def render_cards(selected_filters=None):
    controls = build_filter_controls(
        FACETS, selected_filters, DATASET_FACET_FIELDS, "datasets", id_prefix="datasets"
    )
    return [c for c in walk(controls) if isinstance(c, dbc.Card)]


def header_text(card):
    header = card.children[0]
    return "".join(c for c in header.children if isinstance(c, str)).strip()


class DatasetFiltersTest(unittest.TestCase):
    def test_design_filters_follow_data_modalities(self):
        cards = render_cards()
        self.assertEqual(
            [header_text(card) for card in cards],
            [
                "Data Modalities",
                "Method",
                "Perturbation Type",
                "Readout Type",
                "Readout Dimensionality",
                "Readout Technology",
                "Tissues",
            ],
        )
        for card in cards[1:6]:
            icon = card.children[0].children[0]
            self.assertTrue(icon.className.startswith("bi bi-"))

    def test_design_filter_control_uses_field_as_id(self):
        cards = render_cards()
        control = cards[3].children[1].children
        self.assertEqual(
            control.id,
            {"type": "datasets-facet-filter", "field": "readout_type_labels"},
        )
        self.assertIn(
            {"label": "transcriptomic (15)", "value": "transcriptomic"},
            control.options,
        )
        self.assertEqual(control.value, [])

    def test_selected_design_filter_is_kept(self):
        cards = render_cards({"method_name_labels": ["perturb-seq"]})
        control = cards[1].children[1].children
        self.assertEqual(control.id["field"], "method_name_labels")
        self.assertEqual(control.value, ["Perturb-seq"])


if __name__ == "__main__":
    unittest.main()
