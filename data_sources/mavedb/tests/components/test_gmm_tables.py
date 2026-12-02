from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from data_sources.mavedb.analysis._gmm_stan import CandidateFit
from data_sources.mavedb.analysis.gmm import SamplerSettings, family_schemas, fit_study

FIXTURE_ROOT = Path(__file__).resolve().parents[1] / "fixtures" / "gmm"
REFERENCE_ROOT = FIXTURE_ROOT / "reference"
TABLE_ROOT = FIXTURE_ROOT / "tables"
STUDY_ID = "urn:fixture:gmm-deterministic"

PARAMETER_RENAMES = {
    "frac_non_neut[1]": "frac_ko",
    "frac_non_neut[2]": "frac_del",
    "frac_non_neut[3]": "frac_pos",
    "y_median": "median",
    "y_mad": "mad",
}

SUMMARY_VARIABLE_ORDER = {
    "flexible": (
        "lp__",
        "frac_neut",
        "frac_non_neut[1]",
        "frac_non_neut[2]",
        "frac_non_neut[3]",
        "sigma_neut",
        "beta",
        "delta",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "y_median",
        "y_mad",
    ),
    "ko": (
        "lp__",
        "frac_neut",
        "sigma_neut",
        "beta",
        "delta",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "y_median",
        "y_mad",
    ),
    "del": (
        "lp__",
        "frac_neut",
        "sigma_neut",
        "beta",
        "delta",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "y_median",
        "y_mad",
    ),
    "neut": (
        "lp__",
        "frac_neut",
        "beta",
        "delta",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "sigma_neut",
        "y_median",
        "y_mad",
    ),
    "pos": (
        "lp__",
        "frac_neut",
        "sigma_neut",
        "beta",
        "delta",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "y_median",
        "y_mad",
    ),
}

POSTERIOR_VARIABLES = {
    "flexible": (
        "lp__",
        "frac_neut",
        "frac_non_neut[1]",
        "frac_non_neut[2]",
        "frac_non_neut[3]",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "beta",
        "delta",
        "sigma_neut",
    ),
    "ko": (
        "lp__",
        "frac_neut",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "beta",
        "delta",
        "sigma_neut",
    ),
    "del": (
        "lp__",
        "frac_neut",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "beta",
        "delta",
        "sigma_neut",
    ),
    "neut": (
        "lp__",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "beta",
        "delta",
        "sigma_neut",
    ),
    "pos": (
        "lp__",
        "frac_neut",
        "theta_noise",
        "theta_ko",
        "theta_del",
        "theta_neut",
        "theta_pos",
        "beta",
        "delta",
        "sigma_neut",
    ),
}

STRING_COLUMNS = {
    "scores": {
        "score_urn",
        "hgvs_nt",
        "hgvs_pro",
        "mode_density",
        "mode_sd",
        "model",
    },
    "densities": {"score_urn", "model", "mode", "name"},
    "params": {"score_urn", "model"},
    "posterior": {"score_urn", "model"},
    "fit_summary": {"score_urn", "model", "variable"},
    "loo": {"score_urn", "model"},
}


def _read_reference_table(name: str) -> pd.DataFrame:
    return pd.read_csv(REFERENCE_ROOT / f"{name}.tsv", sep="\t", na_values=["NA"])


class ReferenceRunner:
    """Inject the fixed R draws and summaries without fitting a sampler."""

    def __init__(self) -> None:
        self.draws = _read_reference_table("draws")
        self.posterior_summary = _read_reference_table("posterior_summary")
        self.loo_summary = _read_reference_table("loo_summary")
        self.loo_pointwise = _read_reference_table("loo_pointwise")
        self.candidates: list[str] = []
        self.samples: list[np.ndarray] = []

    def __call__(
        self,
        scores: np.ndarray,
        candidate: str,
        settings: SamplerSettings,
        seed: int | None = None,
    ) -> CandidateFit:
        del settings, seed
        self.candidates.append(candidate)
        self.samples.append(np.asarray(scores, dtype=float).copy())

        candidate_draws = self.draws.loc[self.draws["model"] == candidate].copy()
        candidate_draws.sort_values(["chain", "iteration"], inplace=True)
        candidate_draws.reset_index(drop=True, inplace=True)
        posterior = candidate_draws.loc[
            :, ["iteration", "chain", *POSTERIOR_VARIABLES[candidate]]
        ].copy()
        posterior.rename(columns=PARAMETER_RENAMES, inplace=True)
        posterior.insert(2, "draw", np.arange(1, len(posterior) + 1))

        candidate_summary = self.posterior_summary.loc[
            self.posterior_summary["model"] == candidate
        ].set_index("variable")
        summary = candidate_summary.loc[list(SUMMARY_VARIABLE_ORDER[candidate])]
        fit_summary = summary.reset_index().drop(columns="model")
        params = {
            variable: float(summary.loc[variable, "median"])
            for variable in SUMMARY_VARIABLE_ORDER[candidate]
        }

        loo_row = self.loo_summary.loc[self.loo_summary["model"] == candidate].iloc[0]
        loo = {
            name: float(loo_row[name])
            for name in (
                "elpd_loo",
                "se_elpd_loo",
                "p_loo",
                "se_p_loo",
                "looic",
                "se_looic",
            )
        }
        pointwise = self.loo_pointwise.loc[
            self.loo_pointwise["model"] == candidate
        ].sort_values("observation")
        return CandidateFit(
            candidate=candidate,
            posterior=posterior,
            fit_summary=fit_summary,
            params=params,
            loo=loo,
            pointwise=pointwise["elpd_loo_i"].to_numpy(dtype=float),
            pareto_k=pointwise["pareto_k"].to_numpy(dtype=float),
            warnings=[],
        )


def _assert_table_matches_reference(
    actual: pd.DataFrame,
    expected: pd.DataFrame,
    table: str,
    expected_columns: tuple[str, ...],
) -> None:
    assert actual.columns.tolist() == expected.columns.tolist()
    assert actual.columns.tolist() == list(expected_columns)
    assert len(actual) == len(expected)

    if "top_model" in actual.columns:
        assert actual["top_model"].tolist() == expected["top_model"].tolist()

    string_columns = STRING_COLUMNS[table]
    for column in actual.columns:
        if column == "top_model":
            continue
        if column in string_columns:
            actual_values = actual[column].astype("string").fillna("<NA>")
            expected_values = expected[column].astype("string").fillna("<NA>")
            assert actual_values.tolist() == expected_values.tolist(), column
        else:
            np.testing.assert_allclose(
                actual[column].to_numpy(dtype=float),
                expected[column].to_numpy(dtype=float),
                rtol=1e-8,
                atol=1e-10,
                equal_nan=True,
                err_msg=f"{table}.{column}",
            )


@pytest.mark.parametrize("family", ("flexible", "modes"))
def test_fit_study_matches_all_six_r_generated_tables(family: str) -> None:
    rows = _read_reference_table("transform_inputs")
    runner = ReferenceRunner()
    fit = fit_study(
        STUDY_ID,
        rows,
        family,
        SamplerSettings(max_fit_rows=len(rows)),
        runner=runner,
    )

    expected_candidates = (
        ["flexible"] if family == "flexible" else ["ko", "del", "neut", "pos"]
    )
    assert fit.success
    assert runner.candidates == expected_candidates
    assert all(np.array_equal(runner.samples[0], sample) for sample in runner.samples)
    assert len(runner.samples[0]) == len(rows)

    schemas = family_schemas(family)
    actual_tables = {
        "scores": pd.concat(list(fit.iter_score_chunks()), ignore_index=True),
        "densities": fit.densities,
        "params": fit.params,
        "posterior": fit.posterior,
        "fit_summary": fit.fit_summary,
        "loo": fit.loo_tbl,
    }
    expected_directory = TABLE_ROOT / family
    expected_tables = {
        table: pd.read_csv(
            expected_directory / f"{filename}0.tsv", sep="\t", na_values=["NA"]
        )
        for table, filename in (
            ("scores", "score"),
            ("densities", "density"),
            ("params", "fitted_params"),
            ("posterior", "posterior"),
            ("fit_summary", "fit_summary"),
            ("loo", "loo"),
        )
    }

    for table, actual in actual_tables.items():
        _assert_table_matches_reference(
            actual, expected_tables[table], table, schemas[table]
        )

    assert fit.params["score_urn"].eq(STUDY_ID).all()
    assert fit.loo_tbl["score_urn"].eq(STUDY_ID).all()
    if family == "modes":
        neutral = fit.posterior.loc[fit.posterior["model"] == "neut", "frac_neut"]
        assert neutral.isna().all()
