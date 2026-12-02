from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from data_sources.mavedb.analysis import gmm
from data_sources.mavedb.analysis._gmm_stan import SamplerError


def _candidate_fit(
    candidate: str,
    *,
    elpd_loo: float = 0.0,
    p_loo: float = 1.0,
    pointwise: np.ndarray | None = None,
) -> SimpleNamespace:
    posterior = pd.DataFrame(
        {
            "iteration": [1, 2],
            "chain": [1, 1],
            "draw": [1, 2],
            "lp__": [-10.0, -9.0],
            "frac_neut": [0.8, 0.82],
            "sigma_neut": [0.1, 0.11],
            "beta": [1.5, 1.6],
            "delta": [0.0, 0.01],
            "theta_noise": [0.01, 0.01],
            "theta_ko": [0.1, 0.1],
            "theta_del": [0.1, 0.1],
            "theta_neut": [0.7, 0.7],
            "theta_pos": [0.09, 0.09],
        }
    )
    fit_summary = pd.DataFrame(
        {
            "variable": ["frac_neut"],
            "mean": [0.81],
            "median": [0.81],
            "sd": [0.01],
            "mad": [0.01],
            "q5": [0.8],
            "q95": [0.82],
            "rhat": [1.0],
            "ess_bulk": [100.0],
            "ess_tail": [100.0],
        }
    )
    params = {
        "frac_neut": 0.81,
        "sigma_neut": 0.1,
        "beta": 1.5,
        "delta": 0.0,
        "theta_ko": 0.1,
        "theta_del": 0.1,
        "theta_neut": 0.7,
        "theta_pos": 0.09,
        "theta_noise": 0.01,
        "median": 1.0,
        "mad": 1.4826,
        "lp__": -9.5,
    }
    if candidate == "flexible":
        params.update({"frac_ko": 0.8, "frac_del": 0.19, "frac_pos": 0.01})
        posterior["frac_ko"] = [0.8, 0.79]
        posterior["frac_del"] = [0.19, 0.2]
        posterior["frac_pos"] = [0.01, 0.01]
    return SimpleNamespace(
        candidate=candidate,
        posterior=posterior,
        fit_summary=fit_summary,
        params=params,
        loo={
            "elpd_loo": elpd_loo,
            "se_elpd_loo": 0.5,
            "p_loo": p_loo,
            "se_p_loo": 0.25,
            "looic": -2.0 * elpd_loo,
            "se_looic": 1.0,
        },
        pointwise=np.asarray(pointwise if pointwise is not None else [0.0] * 5),
        pareto_k=np.asarray([0.1, 0.2, 0.3, 0.4, 0.5]),
        warnings=[],
    )


class FixedRunner:
    def __init__(self, fits: dict[str, SimpleNamespace] | None = None):
        self.fits = fits or {}
        self.calls: list[tuple[np.ndarray, str, int | None]] = []

    def __call__(self, scores, candidate, settings, seed=None):
        self.calls.append((np.asarray(scores).copy(), candidate, seed))
        return self.fits.get(candidate, _candidate_fit(candidate))


def _rows() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "score": [0.0, 1.0, 1.0, 2.0, 3.0],
            "hgvs_nt": ["c.1A>G", "c.2A>G", "c.2A>G", None, "c.5A>G"],
            "hgvs_pro": [
                "p.Ala1Val",
                "p.Ala2Val",
                "p.Ala2Val",
                "p.Ala3Val",
                "p.Ala5Val",
            ],
            "dataset_id": ["urn:study"] * 5,
            "source_row": [11, 12, 13, 14, 15],
        }
    )


def test_transforms_are_inverse_and_extreme_logistic_is_unclipped():
    values = np.asarray([0.25, 0.75, 1.5])
    transformed = gmm.f_inv(values, beta=1.4, delta=-0.2)
    assert np.allclose(gmm.f(transformed, beta=1.4, delta=-0.2), values)
    assert np.allclose(
        gmm.g_inv(gmm.g(values, median=0.5, mad=1.25), 0.5, 1.25), values
    )

    extremes = gmm.f_inv(np.asarray([-1e300, 0.0, 1e300]), beta=1.5, delta=0.0)
    assert extremes[0] == 0.0
    assert extremes[1] == 1.0
    assert extremes[2] == 2.0


def test_sampler_seed_zero_is_valid():
    assert gmm.SamplerSettings(seed=0).seed == 0


def test_study_seed_derives_zero_padded_seed_from_mavedb_urn():
    assert gmm.study_seed("urn:mavedb:00000984-a-1") == 9840101
    assert gmm.study_seed("urn:mavedb:00000223-c-2") == 2230302
    assert gmm.study_seed("urn:mavedb:00000001-a-1") == 10101
    assert gmm.study_seed("urn:mavedb:00000045-k-1") == 451101
    assert gmm.study_seed("urn:mavedb:00000451-a-1") == 4510101
    assert gmm.study_seed("urn:mavedb:00000094-a-11") == 940111
    assert gmm.study_seed("urn:mavedb:00000941-a-1") == 9410101
    assert gmm.study_seed("urn-mavedb-00000223-c-2") == 2230302
    assert gmm.study_seed("urn:study") == gmm.study_seed("urn:study")
    assert gmm.study_seed("urn:study") != gmm.study_seed("urn:other-study")


@pytest.mark.parametrize("model", ["flexible", "modes"])
def test_fit_study_uses_derived_per_study_seed_by_default(model: str) -> None:
    runner = FixedRunner()
    settings = gmm.SamplerSettings(seed=None)
    studies = ("urn:mavedb:00000984-a-1", "urn:mavedb:00000223-c-2")

    for study_id in studies:
        result = gmm.fit_study(study_id, _rows(), model, settings, runner=runner)
        assert result.success

    candidates = ["flexible"] if model == "flexible" else ["ko", "del", "neut", "pos"]
    assert [call[1] for call in runner.calls] == candidates * 2
    expected_seeds = [9840101] * len(candidates) + [2230302] * len(candidates)
    assert [call[2] for call in runner.calls] == expected_seeds


@pytest.mark.parametrize("model", ["flexible", "modes"])
@pytest.mark.parametrize("seed", [0, 28, 2**32 - 1])
def test_fit_study_passes_explicit_override_seed_for_every_study_and_candidate(
    model: str, seed: int
) -> None:
    runner = FixedRunner()
    settings = gmm.SamplerSettings(seed=seed)

    for study_id in ("urn:mavedb:00000984-a-1", "urn:mavedb:00000223-c-2"):
        result = gmm.fit_study(study_id, _rows(), model, settings, runner=runner)
        assert result.success

    candidates = ["flexible"] if model == "flexible" else ["ko", "del", "neut", "pos"]
    assert [call[1] for call in runner.calls] == candidates * 2
    assert [call[2] for call in runner.calls] == [seed] * len(runner.calls)


def test_density_retains_r_skew_normal_constants_noise_and_missing_jacobian():
    density = gmm.dflexgmm(
        [0.8, 1.2],
        theta_ko=0.2,
        theta_del=0.2,
        theta_neut=0.2,
        theta_pos=0.2,
        sigma_neut=0.1,
    )
    del_at_location = density.query("mode == 'del' and x == 0.8")["density"].iloc[0]
    pos_at_location = density.query("mode == 'pos' and x == 1.2")["density"].iloc[0]
    noise_density = density.query("mode == 'noise' and x == 1.2")["density"].iloc[0]
    assert del_at_location == pytest.approx(0.2 / (0.7 * np.sqrt(2 * np.pi)))
    assert pos_at_location == pytest.approx(0.2 / (0.7 * np.sqrt(2 * np.pi)))
    assert noise_density == pytest.approx(0.005)

    curves = gmm.transformed_density(
        beta=1.5,
        delta=0.1,
        median=3.0,
        mad=2.0,
        theta_ko=0.2,
        theta_del=0.2,
        theta_neut=0.2,
        theta_pos=0.2,
        length_out=501,
    )
    w_curves = curves.query("mode == 'neut' and name == 'w'")
    w_point = w_curves.iloc[(w_curves["x"] - 1.0).abs().argmin()]
    transformed_x = gmm.f(w_point["x"], beta=1.5, delta=0.1) * 2.0 + 3.0
    s_curves = curves.query("mode == 'neut' and name == 's'")
    s_point = s_curves.iloc[(s_curves["x"] - transformed_x).abs().argmin()]
    assert s_point["density"] == w_point["density"]


def test_deterministic_transforms_match_checked_in_r_reference():
    fixture_dir = Path(__file__).resolve().parents[1] / "fixtures/gmm/reference"
    scores = pd.read_csv(fixture_dir / "transform_inputs.tsv", sep="\t")
    expected_scores = pd.read_csv(fixture_dir / "transformed_scores.tsv", sep="\t")
    expected_density = pd.read_csv(fixture_dir / "transformed_density.tsv", sep="\t")
    summaries = pd.read_csv(fixture_dir / "posterior_summary.tsv", sep="\t")
    scores["s"] = scores["score"]

    for model in expected_scores["model"].drop_duplicates():
        model_summary = summaries.loc[summaries["model"] == model]
        params = {
            gmm.PARAMETER_NAME_MAP.get(row.variable, row.variable): row.median
            for row in model_summary.itertuples()
        }
        actual = gmm.transformed_scores(scores, params)
        expected = expected_scores.loc[expected_scores["model"] == model]
        assert np.allclose(actual["w"], expected["w"], rtol=1e-12, atol=1e-12)
        assert actual["mode_density"].tolist() == expected["mode_density"].tolist()
        assert actual["mode_sd"].tolist() == expected["mode_sd"].tolist()

        density_params = {
            name: params[name]
            for name in (
                "beta",
                "delta",
                "median",
                "mad",
                "theta_ko",
                "theta_del",
                "theta_neut",
                "theta_pos",
                "sigma_neut",
            )
        }
        actual_density = gmm.transformed_density(**density_params, length_out=5)
        expected_for_model = expected_density.loc[expected_density["model"] == model]
        assert actual_density["mode"].tolist() == expected_for_model["mode"].tolist()
        assert actual_density["name"].tolist() == expected_for_model["name"].tolist()
        assert np.allclose(
            actual_density["x"], expected_for_model["x"], rtol=1e-12, atol=1e-12
        )
        assert np.allclose(
            actual_density["density"],
            expected_for_model["density"],
            rtol=1e-10,
            atol=1e-12,
        )


def test_classification_uses_r_tie_order_and_double_location_ko_cutoff():
    density_labels = gmm.classify_point_density(
        [0.5],
        theta_ko=0.0,
        theta_del=0.0,
        theta_neut=0.0,
        theta_pos=0.0,
        sigma_neut=0.1,
    )
    assert density_labels.tolist() == ["noise"]

    ko_boundary = 0.1 + norm.ppf(0.99, loc=0.1, scale=0.05)
    labels = gmm.classify_point_sd([ko_boundary - 1e-9, ko_boundary], 0.1, 0.99)
    assert labels.tolist() == ["ko", "del"]


def test_batch_plan_is_decreasing_tie_broken_and_oversized_studies_stand_alone():
    plan = gmm.plan_batches(
        {"z-small": 5, "b-tie": 5, "oversized": 12, "c-small": 4, "d-small": 3},
        variants_per_batch=10,
    )
    assert plan.batches == (
        ("oversized",),
        ("b-tie", "z-small"),
        ("c-small", "d-small"),
    )
    assert plan.batch_counts == (12, 10, 7)
    assert plan.study_to_batch == {
        "oversized": 1,
        "b-tie": 2,
        "z-small": 2,
        "c-small": 3,
        "d-small": 3,
    }
    assert plan.assignments[0] == (1, "oversized", 12)
    assert plan.studies_for_batch(2) == ("b-tie", "z-small")


def test_family_schemas_freeze_distinct_r_headers_and_catalogue_identity_additions():
    flexible = gmm.family_schemas("flexible")
    modes = gmm.family_schemas("modes", ["dataset_id", "source_row"])
    assert flexible["scores"] == (
        "score_urn",
        "hgvs_nt",
        "hgvs_pro",
        "s",
        "w",
        "mode_density",
        "mode_sd",
        "model",
        "top_model",
    )
    assert modes["scores"][:3] == ("model", "top_model", "score_urn")
    assert modes["scores"][-2:] == ("dataset_id", "source_row")
    assert "frac_ko" in flexible["posterior"]
    assert "frac_ko" not in modes["posterior"]
    assert modes["densities"] == (
        "score_urn",
        "model",
        "top_model",
        "mode",
        "name",
        "x",
        "density",
        "scaled_density",
    )


def test_modes_compare_then_filter_without_rebasing_and_stream_repeated_rows():
    fits = {
        "ko": _candidate_fit(
            "ko", elpd_loo=10.0, p_loo=12.0, pointwise=[1, 2, 3, 4, 5]
        ),
        "del": _candidate_fit(
            "del", elpd_loo=9.5, p_loo=1.0, pointwise=[0, 2, 2, 3, 4]
        ),
        "neut": _candidate_fit(
            "neut", elpd_loo=8.0, p_loo=2.0, pointwise=[0, 1, 3, 3, 5]
        ),
        "pos": _candidate_fit(
            "pos", elpd_loo=100.0, p_loo=1.0, pointwise=[10, 20, 30, 40, 50]
        ),
    }
    runner = FixedRunner(fits)
    settings = gmm.SamplerSettings(seed=123, max_fit_rows=5)
    result = gmm.fit_study("urn:study", _rows(), "modes", settings, runner=runner)

    assert result.success
    assert result.top_model == "del"
    assert runner.calls and [call[1] for call in runner.calls] == [
        "ko",
        "del",
        "neut",
        "pos",
    ]
    assert all(np.array_equal(runner.calls[0][0], call[0]) for call in runner.calls)
    assert [call[2] for call in runner.calls] == [123] * 4
    assert result.loo_tbl["model"].tolist() == ["del", "neut"]
    assert result.loo_tbl.iloc[0]["elpd_diff"] == pytest.approx(-0.5)
    assert result.params["model"].tolist() == ["del", "ko", "neut", "pos"]
    assert result.params["top_model"].tolist() == [True, False, False, False]
    assert (
        result.posterior.loc[result.posterior["model"] == "neut", "frac_neut"]
        .isna()
        .all()
    )
    assert "frac_ko" not in result.posterior.columns
    assert result.densities["scaled_density"].max() == pytest.approx(1.0)

    chunks = list(result.iter_score_chunks(chunk_size=2))
    scores = pd.concat(chunks, ignore_index=True)
    assert len(scores) == 4 * len(_rows())
    assert result.score_row_count == len(scores)
    assert scores.groupby("model", sort=False)["s"].apply(list).to_dict() == {
        candidate: _rows()["score"].tolist()
        for candidate in ("del", "ko", "neut", "pos")
    }
    assert scores["source_row"].tolist()[:5] == [11, 12, 13, 14, 15]


def test_later_candidate_failure_returns_complete_placeholder_schema():
    class LaterFailureRunner(FixedRunner):
        def __call__(self, scores, candidate, settings, seed=None):
            if candidate == "del":
                raise gmm.StudyFitError("synthetic numerical failure")
            fit = super().__call__(scores, candidate, settings, seed)
            if candidate == "ko":
                fit.warnings = ["retained warning"]
            return fit

    result = gmm.fit_study(
        "urn:study",
        _rows(),
        "modes",
        gmm.SamplerSettings(seed=9),
        runner=LaterFailureRunner(),
    )
    assert not result.success
    assert result.top_model is None
    assert result.failure_reason == (
        "StudyFitError: del candidate failed: StudyFitError: synthetic numerical failure"
    )
    assert len(result.sample_row_positions) == 5
    assert result.candidate_warnings == {"ko": ("retained warning",)}
    assert "theta_ko" in result.posterior.columns
    assert "frac_ko" not in result.posterior.columns
    assert len(result.posterior) == 1
    assert len(result.params) == len(result.densities) == len(result.loo_tbl) == 1
    for table in (
        result.params,
        result.posterior,
        result.fit_summary,
        result.densities,
        result.loo_tbl,
    ):
        assert table["score_urn"].tolist() == ["urn:study"]
    score_chunks = list(result.iter_score_chunks(chunk_size=2))
    scores = pd.concat(score_chunks, ignore_index=True)
    assert len(scores) == len(_rows())
    assert scores["s"].tolist() == _rows()["score"].tolist()
    assert scores["model"].isna().all()
    assert scores["top_model"].isna().all()


def test_failed_candidate_preserves_its_warning_and_candidate_identity():
    class WarningFailureRunner(FixedRunner):
        def __call__(self, scores, candidate, settings, seed=None):
            if candidate == "del":
                raise SamplerError(
                    "LOO relative efficiency failed",
                    candidate="del",
                    warnings=["divergent transitions before LOO failure"],
                )
            result = super().__call__(scores, candidate, settings, seed)
            if candidate == "ko":
                result.warnings = ["earlier candidate warning"]
            return result

    result = gmm.fit_study(
        "urn:study",
        _rows(),
        "modes",
        gmm.SamplerSettings(seed=9),
        runner=WarningFailureRunner(),
    )

    assert not result.success
    assert result.failure_reason == (
        "StudyFitError: del candidate failed: "
        "SamplerError: LOO relative efficiency failed"
    )
    assert result.candidate_warnings == {
        "ko": ("earlier candidate warning",),
        "del": ("divergent transitions before LOO failure",),
    }
    for table in (
        result.params,
        result.posterior,
        result.fit_summary,
        result.densities,
        result.loo_tbl,
    ):
        assert table["model"].isna().all()
        assert table.drop(columns=["score_urn", "model"]).isna().all().all()
    score_rows = pd.concat(list(result.iter_score_chunks()), ignore_index=True)
    fitted_columns = [
        "w",
        "mode_density",
        "mode_sd",
        "model",
        "top_model",
    ]
    assert score_rows[fitted_columns].isna().all().all()


def test_zero_mad_is_expected_and_programming_errors_propagate():
    rows = _rows().assign(score=1.0)
    failed = gmm.fit_study(
        "urn:constant",
        rows,
        "flexible",
        gmm.SamplerSettings(seed=11),
        runner=FixedRunner(),
    )
    assert not failed.success
    assert "zero or nonfinite scaled MAD" in failed.failure_reason
    assert len(pd.concat(list(failed.iter_score_chunks()), ignore_index=True)) == len(
        rows
    )

    def programming_error(*args, **kwargs):
        raise TypeError("broken runner contract")

    with pytest.raises(TypeError, match="broken runner contract"):
        gmm.fit_study(
            "urn:programming-error",
            _rows(),
            "flexible",
            gmm.SamplerSettings(seed=11),
            runner=programming_error,
        )
