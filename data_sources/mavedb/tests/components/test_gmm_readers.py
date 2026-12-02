"""End-to-end checks for the downstream R GMM output reader."""

from __future__ import annotations

import csv
import shutil
import subprocess
from pathlib import Path

import pytest

TEST_DIR = Path(__file__).resolve().parent
FIXTURE_DIR = TEST_DIR.parent / "fixtures" / "gmm"
READER = TEST_DIR / "read_gmm_outputs.R"


@pytest.fixture(scope="module")
def rscript() -> str:
    executable = shutil.which("Rscript")
    if executable is None:
        pytest.skip("Rscript is not installed")
    result = subprocess.run(
        [
            executable,
            "--vanilla",
            "-e",
            'if (!requireNamespace("readr", quietly = TRUE)) quit(status = 1)',
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    if result.returncode:
        pytest.skip("R package readr is not installed")
    return executable


def _run_reader(rscript: str, directory: Path, family: str) -> str:
    result = subprocess.run(
        [rscript, "--vanilla", str(READER), str(directory), family, "0"],
        check=True,
        capture_output=True,
        text=True,
    )
    return result.stdout.strip()


@pytest.mark.parametrize(
    ("directory", "family", "summary"),
    [
        (FIXTURE_DIR / "tables" / "flexible", "flexible", "1 successful, 0 failed"),
        (FIXTURE_DIR / "tables" / "modes", "modes", "1 successful, 0 failed"),
        (
            FIXTURE_DIR / "reader_filtered_best_modes",
            "modes",
            "1 successful, 0 failed",
        ),
        (
            FIXTURE_DIR / "reader_all_failed_modes",
            "modes",
            "0 successful, 1 failed",
        ),
    ],
)
def test_reader_accepts_fixed_success_and_failure_cases(
    rscript: str, directory: Path, family: str, summary: str
) -> None:
    assert summary in _run_reader(rscript, directory, family)


def test_reader_accepts_mixed_success_and_empty_failure(
    rscript: str, tmp_path: Path
) -> None:
    source = FIXTURE_DIR / "tables" / "modes"
    directory = tmp_path / "mixed"
    shutil.copytree(source, directory)

    for table_name in (
        "density0.tsv",
        "fitted_params0.tsv",
        "posterior0.tsv",
        "fit_summary0.tsv",
        "loo0.tsv",
    ):
        path = directory / table_name
        with path.open(newline="", encoding="utf-8") as handle:
            header = next(csv.reader(handle, delimiter="\t"))
        sentinel = {column: "NA" for column in header}
        sentinel["score_urn"] = "NA"
        with path.open("a", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=header,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writerow(sentinel)

    assert "1 successful, 1 failed" in _run_reader(rscript, directory, "modes")


def test_flexible_reader_does_not_apply_modes_p_loo_cutoff(
    rscript: str, tmp_path: Path
) -> None:
    source = FIXTURE_DIR / "tables" / "flexible"
    directory = tmp_path / "flexible-high-p-loo"
    shutil.copytree(source, directory)
    path = directory / "loo0.tsv"

    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        header = reader.fieldnames
    assert header is not None and len(rows) == 1
    rows[0]["p_loo"] = "13"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=header,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    assert "1 successful, 0 failed" in _run_reader(rscript, directory, "flexible")
