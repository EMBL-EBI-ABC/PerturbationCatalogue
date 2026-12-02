"""Exercise native GMM exports through the complete report command."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

MAVEDB_ROOT = Path(__file__).resolve().parents[2]
CLI = MAVEDB_ROOT / "scripts" / "summary_plot_batch.py"


@pytest.mark.parametrize("model", ["modes", "flexible"])
def test_native_cli_renders_indexed_fitter_exports_from_another_cwd(
    tmp_path: Path, model: str
) -> None:
    gmm_dir = MAVEDB_ROOT / "tests" / "fixtures" / "gmm" / "tables" / model
    study_id = "urn:fixture:gmm-deterministic"
    metadata = tmp_path / "metadata.tsv"
    pd.DataFrame(
        [
            {
                "dataset_id": study_id,
                "target_name": "Fixture protein",
                "identifier_uniprot": "P12345",
                "organism": "Homo sapiens",
                "n_analyzed_variants": 4,
                "n_positions": 2,
                "single_mutations": True,
                "multiple_mutations": False,
                "offset_uniprot": 0,
                "primary_analysis": "maves",
            }
        ]
    ).to_csv(metadata, sep="\t", index=False)
    environment = os.environ.copy()
    environment.setdefault("MPLCONFIGDIR", str(tmp_path / "matplotlib"))
    output = tmp_path / "figures"

    result = subprocess.run(
        [
            sys.executable,
            str(CLI),
            "--gmm-dir",
            str(gmm_dir),
            "--meta",
            str(metadata),
            "--model",
            model,
            "--out",
            str(output),
        ],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
        timeout=90,
    )

    assert result.returncode == 0, result.stderr
    assert "Generating figure 1/1" in result.stderr
    pdfs = list((output / "maves" / f"studies_{model}").glob("*.pdf"))
    assert [pdf.name for pdf in pdfs] == ["urn_fixture_gmm_deterministic.pdf"]
    assert pdfs[0].read_bytes().startswith(b"%PDF-")
