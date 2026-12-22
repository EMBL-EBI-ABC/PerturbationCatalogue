"""Run with the frontend environment: python -m unittest discover -s tests."""

import sys
import unittest
from pathlib import Path

import dash
from dash import html

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
app = dash.Dash(__name__, use_pages=True, pages_folder="")
from pages.dataset import _create_field_display, _ontology_id_to_url


def _value_children(field_display):
    """Return the label links/spans inside a field display row."""
    return field_display.children[1].children.children


class OntologyIdToUrlTest(unittest.TestCase):
    def test_prefixed_ids_link_to_ols4(self):
        self.assertTrue(
            _ontology_id_to_url("EFO:0003317").startswith(
                "https://www.ebi.ac.uk/ols4/ontologies/efo/classes/"
            )
        )
        self.assertTrue(
            _ontology_id_to_url("NCIT:C184729").startswith(
                "https://www.ebi.ac.uk/ols4/ontologies/ncit/classes/"
            )
        )

    def test_ids_without_prefix_have_no_url(self):
        # Lung adenocarcinoma is stored with the UMLS CUI C0152013 (issue #350)
        self.assertIsNone(_ontology_id_to_url("C0152013"))
        self.assertIsNone(_ontology_id_to_url(""))
        self.assertIsNone(_ontology_id_to_url("EFO:"))


class FieldDisplayLinksTest(unittest.TestCase):
    def test_id_without_prefix_is_shown_as_plain_text(self):
        row = _create_field_display(
            "disease_labels", ["Lung adenocarcinoma"], ["C0152013"]
        )
        children = _value_children(row)
        self.assertEqual(len(children), 1)
        self.assertIsInstance(children[0], html.Span)
        self.assertEqual(children[0].children, "Lung adenocarcinoma")

    def test_pipe_joined_treatments_get_one_link_each(self):
        # Example from the arce_2025 dataset (issue #333)
        row = _create_field_display(
            "treatment_labels",
            ["anti-CD3 antibody|anti-CD28 antibody|anti-CD2 antibody"],
            ["EFO:0003317|EFO:0003304|NCIT:C184729"],
        )
        links = [c for c in _value_children(row) if isinstance(c, html.A)]
        self.assertEqual(
            [link.children for link in links],
            ["anti-CD3 antibody", "anti-CD28 antibody", "anti-CD2 antibody"],
        )
        self.assertIn("/ontologies/efo/", links[0].href)
        self.assertIn("EFO_0003317", links[0].href)
        self.assertIn("EFO_0003304", links[1].href)
        self.assertIn("/ontologies/ncit/", links[2].href)
        self.assertIn("NCIT_C184729", links[2].href)

    def test_labels_and_ids_with_different_parts_are_not_linked(self):
        # Live arce_2025 data: the label and ID lists come in a different order,
        # so linking by position would give each treatment a wrong term
        row = _create_field_display(
            "treatment_labels",
            [
                "Untreated Control",
                "anti-CD3 antibody|anti-CD28 antibody|anti-CD2 antibody",
            ],
            ["EFO:0003317|EFO:0003304|NCIT:C184729", "NCIT:C184729"],
        )
        children = _value_children(row)
        self.assertFalse(any(isinstance(c, html.A) for c in children))
        self.assertEqual(children[0].children, "Untreated Control")
        self.assertEqual(
            children[2].children,
            "anti-CD3 antibody|anti-CD28 antibody|anti-CD2 antibody",
        )

    def test_separators_with_repeated_labels(self):
        row = _create_field_display(
            "cell_type_labels",
            ["T cell", "B cell", "T cell"],
            ["CL:0000084", "CL:0000236", "CL:0000084"],
        )
        separators = [c for c in _value_children(row) if c.children == ", "]
        self.assertEqual(len(separators), 2)


if __name__ == "__main__":
    unittest.main()
