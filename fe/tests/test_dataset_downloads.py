"""Run with the frontend environment: python -m unittest discover -s tests."""

import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import dash

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
app = dash.Dash(__name__, use_pages=True, pages_folder="")
from pages.data_download import layout as download_page
from pages.dataset import render_dataset


class DatasetDownloadsTest(unittest.TestCase):
    def test_h5ad_links_share_metadata_row_only_for_reprocessed_perturb_seq(self):
        for modality, reprocessed, expected_count in (
            ("Perturb-seq", True, 3),
            ("Perturb-seq", False, 1),
            ("MAVE", True, 1),
            ("CRISPR screen", True, 1),
        ):
            with self.subTest(modality=modality, reprocessed=reprocessed):
                metadata = {
                    "data_modalities": [modality],
                    "perturb_seq_reprocessed": reprocessed,
                }
                with patch(
                    "pages.dataset.fetch_dataset", return_value=(metadata, None)
                ):
                    content, _, _ = render_dataset({"dataset_id": "demo"})
                top_row = content.children[1]
                self.assertEqual(len(top_row.children), expected_count)
                self.assertTrue(top_row.children[0].href.endswith("?format=metadata"))
                if expected_count == 3:
                    self.assertTrue(top_row.children[1].href.endswith("?format=h5ad"))
                    self.assertTrue(
                        top_row.children[2].href.endswith("?format=filtered.h5ad")
                    )
                data_section = content.children[3]
                self.assertEqual(
                    data_section.children[1].children,
                    (
                        "Differential Expression (DEA)"
                        if modality == "Perturb-seq"
                        else "Data"
                    ),
                )
                data_links = data_section.children[3].children
                self.assertEqual(len(data_links), 2)
                label = "DEA" if modality == "Perturb-seq" else "full data"
                self.assertEqual(
                    data_links[0].children.children[-1], f"Download {label} (Parquet)"
                )

    def test_mirror_command_uses_the_backend_release(self):
        directory = (
            "ftp.ebi.ac.uk/pub/databases/PerturbationCatalogue/releases/2042.03/"
        )
        release = {"version": "2042.03", "download_url": f"https://{directory}"}
        with patch("pages.data_download.fetch_release", return_value=release):
            heading, _, command, _, link = download_page().children.children.children
        self.assertEqual(heading.children, "Data download")
        self.assertIn(f"rsync://{directory}", command.children.children)
        self.assertIn("./PerturbationCatalogue-2042.03/", command.children.children)
        self.assertEqual(link.href, release["download_url"])

    def test_mirror_is_unavailable_without_a_release(self):
        with patch("pages.data_download.fetch_release", return_value=None):
            _, message = download_page().children.children.children
        self.assertIn("unavailable", message.children)


if __name__ == "__main__":
    unittest.main()
