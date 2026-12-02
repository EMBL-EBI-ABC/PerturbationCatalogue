"""Command-line tests for bounded MaveDB GMM profiles."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "fit_gmm_batch.py"


def _run_cli(cwd: Path, *arguments: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *arguments],
        cwd=cwd,
        capture_output=True,
        text=True,
        check=False,
    )


def _json_lines(stdout: str) -> list[dict[str, object]]:
    return [json.loads(line) for line in stdout.splitlines() if line.startswith("{")]


def test_help_works_from_an_unrelated_working_directory(tmp_path: Path) -> None:
    result = _run_cli(tmp_path, "--help")

    assert result.returncode == 0
    assert "--profile {production,smoke}" in result.stdout
    assert "--variants_per_batch" in result.stdout
    assert "--memory-budget-mb" in result.stdout


def test_smoke_list_batches_uses_repo_fixtures_from_any_cwd(tmp_path: Path) -> None:
    output_dir = tmp_path / "list-only-output"
    result = _run_cli(
        tmp_path,
        "--profile",
        "smoke",
        "--list-batches",
        "--out",
        str(output_dir),
    )

    assert result.returncode == 0, result.stderr
    records = _json_lines(result.stdout)
    assert len(records) == 2
    effective, summary = records
    assert effective["event"] == "effective_config"
    assert effective["profile"] == "smoke"
    assert str(effective["scores"]).endswith("/pipeline/assets/gmm-smoke/scores.tsv")
    assert effective["settings"]["chains"] == 2
    assert effective["settings"]["parallel_chains"] == 1
    assert effective["settings"]["iter_warmup"] == 200
    assert effective["settings"]["iter_sampling"] == 200
    assert effective["settings"]["seed"] is None
    assert effective["settings"]["memory_budget_mb"] == 2048
    assert effective["max_studies"] == 1
    assert effective["max_study_rows"] == 500
    assert summary["status"] == "batch_plan"
    assert summary["batch_count"] >= 1
    assert summary["eligible_study_count"] == 1
    assert summary["processed_study_count"] == 0
    assert summary["assignments"]
    assert not output_dir.exists()


def test_list_batches_does_not_import_cmdstan_or_arviz(tmp_path: Path) -> None:
    command = """
import importlib.util, json, sys
from pathlib import Path
script = Path(sys.argv[1])
spec = importlib.util.spec_from_file_location('fit_gmm_batch', script)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
status = module.main(['--profile', 'smoke', '--list-batches'])
print('IMPORTS ' + json.dumps({name: name in sys.modules for name in ('cmdstanpy', 'arviz')}))
raise SystemExit(status)
"""
    result = subprocess.run(
        [sys.executable, "-c", command, str(SCRIPT)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    import_line = next(
        line for line in result.stdout.splitlines() if line.startswith("IMPORTS ")
    )
    assert json.loads(import_line.removeprefix("IMPORTS ")) == {
        "cmdstanpy": False,
        "arviz": False,
    }


def test_unsupported_study_type_is_rejected_before_input_validation(
    tmp_path: Path,
) -> None:
    result = _run_cli(
        tmp_path,
        "--study_type",
        "mpra",
        "--input-format",
        "legacy",
        "--list-batches",
    )

    assert result.returncode == 2
    assert "only --study_type maves is supported" in result.stderr
    assert "requires explicit --scores and --meta" not in result.stderr


def test_legacy_input_requires_both_explicit_paths(tmp_path: Path) -> None:
    result = _run_cli(tmp_path, "--input-format", "legacy", "--list-batches")

    assert result.returncode == 2
    assert "legacy input requires explicit --scores and --meta paths" in result.stderr


def test_invalid_sampler_settings_fail_before_result_directory_creation(
    tmp_path: Path,
) -> None:
    output_dir = tmp_path / "results"
    result = _run_cli(
        tmp_path,
        "--profile",
        "smoke",
        "--iter-sampling",
        "0",
        "--out",
        str(output_dir),
    )

    assert result.returncode == 2
    assert "iter_sampling must be a positive integer" in result.stderr
    assert not output_dir.exists()


def test_smoke_overrides_are_recorded_and_profile_caps_are_enforced(
    tmp_path: Path,
) -> None:
    valid = _run_cli(
        tmp_path,
        "--profile",
        "smoke",
        "--list-batches",
        "--max-study-rows",
        "300",
        "--max-fit-rows",
        "200",
        "--seed",
        "124",
    )

    assert valid.returncode == 0, valid.stderr
    effective = _json_lines(valid.stdout)[0]
    assert effective["max_study_rows"] == 300
    assert effective["settings"]["max_fit_rows"] == 200
    assert effective["settings"]["seed"] == 124
    assert effective["explicit_overrides"]["max_study_rows"] == 300
    assert effective["explicit_overrides"]["max_fit_rows"] == 200

    output_dir = tmp_path / "too-many-rows"
    invalid = _run_cli(
        tmp_path,
        "--profile",
        "smoke",
        "--list-batches",
        "--max-study-rows",
        "501",
        "--out",
        str(output_dir),
    )
    assert invalid.returncode == 2
    assert "smoke profile caps selected rows at 500" in invalid.stderr
    assert not output_dir.exists()
