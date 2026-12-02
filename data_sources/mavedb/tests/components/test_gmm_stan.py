"""Focused parity and streaming tests for the CmdStan GMM adapter."""

from __future__ import annotations

import csv
import importlib.util
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

MODULE_PATH = Path(__file__).resolve().parents[2] / "analysis" / "_gmm_stan.py"
MODULE_SPEC = importlib.util.spec_from_file_location("mavedb_gmm_stan", MODULE_PATH)
gmm_stan = importlib.util.module_from_spec(MODULE_SPEC)
sys.modules[MODULE_SPEC.name] = gmm_stan
MODULE_SPEC.loader.exec_module(gmm_stan)

CmdStanRunner = gmm_stan.CmdStanRunner
SamplerError = gmm_stan.SamplerError
_read_cmdstan_csvs = gmm_stan._read_cmdstan_csvs
DiskLogLikelihood = gmm_stan.DiskLogLikelihood
_evict_and_close_mmap = gmm_stan._evict_and_close_mmap
compute_loo = gmm_stan.compute_loo
_included_stan_files = gmm_stan._included_stan_files
STAN_DIR = gmm_stan.STAN_DIR
summarize_draws = gmm_stan.summarize_draws


FIXTURE_DIR = Path(__file__).resolve().parents[1] / "fixtures" / "gmm" / "reference"


def _reference_models() -> list[str]:
    return ["flexible", "ko", "del", "neut", "pos"]


def _read_log_lik_array(frame: pd.DataFrame) -> np.ndarray:
    draws = int(frame["iteration"].max())
    chains = int(frame["chain"].max())
    observations = int(frame["observation"].max())
    values = np.empty((draws, chains, observations), dtype=np.float64)
    for chain in range(1, chains + 1):
        chain_rows = frame.loc[frame["chain"] == chain]
        for observation in range(1, observations + 1):
            rows = chain_rows.loc[chain_rows["observation"] == observation].sort_values(
                "iteration"
            )
            values[:, chain - 1, observation - 1] = rows["value"].to_numpy(
                dtype=np.float64
            )
    return values


def _read_selected_log_lik_array(frame: pd.DataFrame) -> np.ndarray:
    observations = sorted(frame["observation"].unique())
    draws = int(frame["iteration"].max())
    chains = int(frame["chain"].max())
    values = np.empty((draws, chains, len(observations)), dtype=np.float64)
    for observation_index, observation in enumerate(observations):
        observation_rows = frame.loc[frame["observation"] == observation]
        for chain in range(1, chains + 1):
            rows = observation_rows.loc[observation_rows["chain"] == chain].sort_values(
                "iteration"
            )
            values[:, chain - 1, observation_index] = rows["value"].to_numpy(
                dtype=np.float64
            )
    return values


def test_summarize_draws_matches_shared_r_reference() -> None:
    draws = pd.read_csv(FIXTURE_DIR / "draws.tsv", sep="\t")
    expected = pd.read_csv(FIXTURE_DIR / "posterior_summary.tsv", sep="\t")

    for model in _reference_models():
        model_draws = draws.loc[draws["model"] == model].drop(columns="model")
        model_draws = model_draws.dropna(axis="columns", how="all")
        actual = summarize_draws(model_draws)
        model_expected = expected.loc[expected["model"] == model].drop(columns="model")
        model_expected["variable"] = model_expected["variable"].replace(
            {
                "frac_non_neut[1]": "frac_ko",
                "frac_non_neut[2]": "frac_del",
                "frac_non_neut[3]": "frac_pos",
                "y_median": "median",
                "y_mad": "mad",
            }
        )
        joined = model_expected.merge(actual, on="variable", suffixes=("_r", "_py"))

        assert len(joined) == len(model_expected)
        for metric in [
            "mean",
            "median",
            "sd",
            "mad",
            "q5",
            "q95",
            "rhat",
            "ess_bulk",
            "ess_tail",
        ]:
            np.testing.assert_allclose(
                joined[f"{metric}_py"],
                joined[f"{metric}_r"],
                rtol=1e-8,
                atol=1e-10,
                equal_nan=True,
            )


def test_compute_loo_matches_chain_aware_r_reference() -> None:
    log_lik = pd.read_csv(FIXTURE_DIR / "log_lik.tsv", sep="\t")
    expected_relative_eff = pd.read_csv(FIXTURE_DIR / "relative_eff.tsv", sep="\t")
    expected_pointwise = pd.read_csv(FIXTURE_DIR / "loo_pointwise.tsv", sep="\t")
    expected_summary = pd.read_csv(FIXTURE_DIR / "loo_summary.tsv", sep="\t")

    for model in _reference_models():
        model_log_lik = log_lik.loc[log_lik["model"] == model]
        result = compute_loo(_read_log_lik_array(model_log_lik))

        model_reff = expected_relative_eff.loc[
            expected_relative_eff["model"] == model
        ].sort_values("observation")
        model_pointwise = expected_pointwise.loc[
            expected_pointwise["model"] == model
        ].sort_values("observation")
        np.testing.assert_allclose(
            result.relative_eff,
            model_reff["relative_eff"].to_numpy(),
            rtol=1e-8,
            atol=1e-10,
        )
        np.testing.assert_allclose(
            result.pointwise,
            model_pointwise["elpd_loo_i"].to_numpy(),
            rtol=1e-8,
            atol=1e-10,
        )
        np.testing.assert_allclose(
            result.lpd_i,
            model_pointwise["lpd_i"].to_numpy(),
            rtol=1e-8,
            atol=1e-10,
        )
        np.testing.assert_allclose(
            result.p_loo_i,
            model_pointwise["p_loo_i"].to_numpy(),
            rtol=1e-8,
            atol=1e-10,
        )
        np.testing.assert_allclose(
            result.pareto_k,
            model_pointwise["pareto_k"].to_numpy(),
            rtol=1e-8,
            atol=1e-10,
        )

        model_summary = expected_summary.loc[expected_summary["model"] == model].iloc[0]
        for metric, value in result.summary.items():
            assert value == pytest.approx(
                float(model_summary[metric]), rel=1e-8, abs=1e-10
            )


def test_compute_loo_matches_r_fixed_tail_with_repeated_cutoff_weights() -> None:
    fixture_dir = FIXTURE_DIR.parent / "psis_ties"
    log_lik = pd.read_csv(fixture_dir / "log_lik.tsv", sep="\t")
    expected = pd.read_csv(fixture_dir / "loo_pointwise.tsv", sep="\t")
    result = compute_loo(_read_selected_log_lik_array(log_lik))

    np.testing.assert_allclose(
        result.relative_eff,
        expected["relative_eff"].to_numpy(),
        rtol=1e-10,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        result.lpd_i,
        expected["lpd_i"].to_numpy(),
        rtol=1e-10,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        result.pointwise,
        expected["elpd_loo_i"].to_numpy(),
        rtol=1e-10,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        result.p_loo_i,
        expected["p_loo_i"].to_numpy(),
        rtol=1e-10,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        result.pareto_k,
        expected["pareto_k"].to_numpy(),
        rtol=1e-10,
        atol=1e-12,
    )
    assert result.pareto_k[2] > 1.7


def test_constant_draws_have_missing_diagnostics_and_r_mad_constant() -> None:
    draws = {"fixed": np.full((2, 8), 3.0)}

    result = summarize_draws(draws).iloc[0]

    assert result["mean"] == 3.0
    assert result["median"] == 3.0
    assert result["mad"] == 0.0
    assert np.isnan(result["rhat"])
    assert np.isnan(result["ess_bulk"])
    assert np.isnan(result["ess_tail"])


def test_constant_likelihood_relative_efficiency_is_an_expected_failure() -> None:
    constant_log_lik = np.full((20, 2, 1), -0.5)

    with pytest.raises(SamplerError, match="relative efficiency"):
        compute_loo(constant_log_lik)


def test_disk_likelihood_uses_budgeted_blocks_and_evicts_mapped_pages(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    rng = np.random.default_rng(17)
    chain_draws = rng.normal(loc=-1.0, scale=0.3, size=(2, 40, 400))
    likelihood_path = tmp_path / "log_lik.bin"
    chain_draws.astype(np.float64).tofile(likelihood_path)
    store = DiskLogLikelihood(
        path=likelihood_path,
        chains=2,
        draws=40,
        observations=400,
    )
    block_sizes: list[int] = []
    block_bytes: list[int] = []
    evicted_mappings = 0
    original_read = DiskLogLikelihood.read_observation_block
    original_evict = gmm_stan._evict_and_close_mmap

    def record_read(
        disk_store: DiskLogLikelihood,
        start: int,
        stop: int,
    ) -> np.ndarray:
        block_sizes.append(stop - start)
        block = original_read(disk_store, start, stop)
        block_bytes.append(block.nbytes)
        return block

    def record_evict(mapping: object) -> None:
        nonlocal evicted_mappings
        original_evict(mapping)
        assert mapping.closed
        evicted_mappings += 1

    monkeypatch.setattr(DiskLogLikelihood, "read_observation_block", record_read)
    monkeypatch.setattr(gmm_stan, "_evict_and_close_mmap", record_evict)

    disk_result = compute_loo(store, memory_budget_mb=1)
    array_result = compute_loo(chain_draws.transpose(1, 0, 2))

    assert len(block_sizes) == 2
    assert max(block_sizes) < store.observations
    assert max(block_bytes) <= (1024**2) // 8
    assert evicted_mappings == len(block_sizes)
    np.testing.assert_allclose(disk_result.pointwise, array_result.pointwise)
    np.testing.assert_allclose(disk_result.pareto_k, array_result.pareto_k)


def _write_chain_csv(path: Path, chain: int) -> None:
    header = [
        "lp__",
        "frac_neut",
        "frac_non_neut.1",
        "frac_non_neut.2",
        "frac_non_neut.3",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "beta",
        "delta",
        "sigma_neut",
        "y_median",
        "y_mad",
        "log_lik.1",
        "log_lik.2",
        "divergent__",
        "treedepth__",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        handle.write("# mock CmdStan output\n")
        writer = csv.writer(handle)
        writer.writerow(header)
        handle.write("\n# Adaptation terminated\n")
        for iteration in range(1, 4):
            writer.writerow(
                [
                    -chain * 10.0 - iteration,
                    0.6 + chain / 10 + iteration / 100,
                    0.7,
                    0.2,
                    0.1,
                    0.01,
                    0.02,
                    0.03,
                    0.8,
                    0.1,
                    1.2,
                    -0.1,
                    0.1,
                    10.0,
                    1.4826,
                    -1.0 * chain - iteration / 10,
                    -2.0 * chain - iteration / 10,
                    int(chain == 2 and iteration == 1),
                    8,
                ]
            )


@pytest.fixture
def mock_chain_csvs(tmp_path: Path) -> list[str]:
    paths = []
    for chain in (1, 2):
        path = tmp_path / f"chain-{chain}.csv"
        _write_chain_csv(path, chain)
        paths.append(str(path))
    return paths


def test_cmdstan_csv_reader_streams_log_lik_and_assigns_one_based_draw_ids(
    mock_chain_csvs: list[str], tmp_path: Path
) -> None:
    posterior, scalar_draws, log_lik, warnings = _read_cmdstan_csvs(
        csv_files=mock_chain_csvs,
        candidate="flexible",
        chains=2,
        iterations=3,
        observations=2,
        scratch=tmp_path,
        max_treedepth=8,
    )
    try:
        assert posterior[["iteration", "chain", "draw"]].values.tolist() == [
            [1, 1, 1],
            [2, 1, 2],
            [3, 1, 3],
            [1, 2, 4],
            [2, 2, 5],
            [3, 2, 6],
        ]
        assert posterior["frac_ko"].tolist() == [0.7] * 6
        assert posterior["frac_del"].tolist() == [0.2] * 6
        assert posterior["frac_pos"].tolist() == [0.1] * 6
        assert scalar_draws["frac_neut"].shape == (2, 3)
        assert isinstance(log_lik, DiskLogLikelihood)
        assert log_lik.shape == (3, 2, 2)
        block = log_lik.read_observation_block(0, 2)
        assert block.shape == (2, 3, 2)
        assert block[0, 0].tolist() == pytest.approx([-1.1, -2.1])
        assert any("divergent transitions" in warning for warning in warnings)
        assert any("max_treedepth=8" in warning for warning in warnings)
    finally:
        if "block" in locals():
            del block
        del log_lik


def test_neutral_csv_export_omits_frac_neut_but_keeps_it_for_summaries(
    mock_chain_csvs: list[str], tmp_path: Path
) -> None:
    posterior, scalar_draws, log_lik, _ = _read_cmdstan_csvs(
        csv_files=mock_chain_csvs,
        candidate="neut",
        chains=2,
        iterations=3,
        observations=2,
        scratch=tmp_path,
        max_treedepth=10,
    )
    try:
        assert "frac_neut" not in posterior
        assert "frac_neut" in scalar_draws
        assert "frac_neut" in summarize_draws(scalar_draws)["variable"].tolist()
    finally:
        del log_lik


def test_model_digest_source_collection_includes_unquoted_shared_stan() -> None:
    sources = _included_stan_files(STAN_DIR / "fixed_gmm_flexible.stan")

    assert {source.name for source in sources} == {
        "fixed_gmm_flexible.stan",
        "functions.stan",
    }


def test_runner_classifies_zero_mad_as_expected_failure() -> None:
    with pytest.raises(SamplerError, match="MAD is zero"):
        CmdStanRunner()(np.array([2.0, 2.0, 2.0]), "flexible", object())


def test_sampler_error_keeps_optional_candidate_and_warnings() -> None:
    legacy_error = SamplerError("legacy caller")
    enriched_error = SamplerError(
        "candidate failed", candidate="del", warnings=["divergent transitions"]
    )

    assert legacy_error.candidate is None
    assert legacy_error.warnings == ()
    assert enriched_error.candidate == "del"
    assert enriched_error.warnings == ("divergent transitions",)


def test_runner_enriches_loo_failure_with_sampler_warnings(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    scratch = tmp_path / "retained-scratch"
    scratch.mkdir()
    monkeypatch.setattr(gmm_stan.tempfile, "mkdtemp", lambda **kwargs: str(scratch))

    class FakeModel:
        def sample(self, **kwargs):
            return SimpleNamespace(
                runset=SimpleNamespace(
                    csv_files=["fake.csv"], stdout_files=["fake.stdout"]
                )
            )

    runner = CmdStanRunner(cache_dir=tmp_path / "cache")
    runner.get_cmdstan_model = lambda candidate: FakeModel()
    monkeypatch.setattr(
        gmm_stan,
        "_read_cmdstan_csvs",
        lambda **kwargs: (
            pd.DataFrame(),
            {},
            object(),
            ["divergent transitions from CSV"],
        ),
    )
    monkeypatch.setattr(
        gmm_stan, "_diagnostic_warnings", lambda paths: ["CmdStan treedepth warning"]
    )
    monkeypatch.setattr(
        gmm_stan,
        "summarize_draws",
        lambda draws: pd.DataFrame({"variable": ["beta"], "median": [1.0]}),
    )

    def fail_loo(log_lik, memory_budget_mb):
        raise SamplerError("relative efficiency failed", warnings=["LOO warning"])

    monkeypatch.setattr(gmm_stan, "compute_loo", fail_loo)
    settings = SimpleNamespace(
        chains=2,
        parallel_chains=1,
        iter_warmup=1,
        iter_sampling=2,
        refresh=0,
        memory_budget_mb=128,
        adapt_delta=0.9,
        max_treedepth=10,
        seed=None,
    )

    with pytest.raises(SamplerError, match="relative efficiency failed") as caught:
        runner(np.array([0.0, 1.0, 2.0, 3.0]), "del", settings)

    assert caught.value.candidate == "del"
    assert caught.value.warnings == (
        "divergent transitions from CSV",
        "CmdStan treedepth warning",
        "LOO warning",
    )
