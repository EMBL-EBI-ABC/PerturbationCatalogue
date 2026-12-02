from __future__ import annotations

import csv
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from data_sources.mavedb.analysis import _gmm_batch
from data_sources.mavedb.analysis._gmm_stan import SamplerError
from data_sources.mavedb.analysis.gmm import SamplerSettings, family_schemas


class FakePreparedInputs:
    def __init__(self, root: Path, frames: dict[str, pd.DataFrame], counts=None):
        self.frames = frames
        self.study_counts = counts or {
            study_id: len(frame) for study_id, frame in frames.items()
        }
        self.study_qc = {
            study_id: {
                "raw_rows": count + 1,
                "eligible_rows": count,
                "selected_rows": len(frames[study_id]),
                "excluded_rows": 1,
                "selected_text_bytes": 400,
            }
            for study_id, count in self.study_counts.items()
        }
        self.exclusions_path = root / "input_exclusions.tsv"
        self.eligibility_path = root / "input_eligibility.tsv"
        self.exclusions_path.write_text("study_id\tsource_row\treason\n")
        self.eligibility_path.write_text("study_id\teligible_rows\n")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        return None

    def iter_studies(self, study_ids):
        for study_id in study_ids:
            yield study_id, self.frames[study_id].copy()


def _scores(study_id: str, values: list[float]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "dataset_id": [study_id] * len(values),
            "source_row": list(range(1, len(values) + 1)),
            "score_urn": [study_id] * len(values),
            "hgvs_nt": [None] * len(values),
            "hgvs_pro": [f"p.Ala{index + 1}Val" for index in range(len(values))],
            "score": values,
        }
    )


def _fixed_fit(candidate: str, observation_count: int) -> SimpleNamespace:
    posterior = pd.DataFrame(
        {
            "iteration": [1, 2],
            "chain": [1, 1],
            "draw": [1, 2],
            "lp__": [-10.0, -9.0],
            "frac_neut": [0.8, 0.82],
            "frac_ko": [0.8, 0.79],
            "frac_del": [0.19, 0.2],
            "frac_pos": [0.01, 0.01],
            "theta_noise": [0.01, 0.01],
            "theta_ko": [0.1, 0.1],
            "theta_del": [0.1, 0.1],
            "theta_neut": [0.7, 0.7],
            "theta_pos": [0.09, 0.09],
            "beta": [1.5, 1.6],
            "delta": [0.0, 0.01],
            "sigma_neut": [0.1, 0.11],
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
    return SimpleNamespace(
        candidate=candidate,
        posterior=posterior,
        fit_summary=fit_summary,
        params={
            "lp__": -9.5,
            "frac_neut": 0.81,
            "frac_ko": 0.8,
            "frac_del": 0.19,
            "frac_pos": 0.01,
            "sigma_neut": 0.1,
            "beta": 1.5,
            "delta": 0.0,
            "theta_noise": 0.01,
            "theta_ko": 0.1,
            "theta_del": 0.1,
            "theta_neut": 0.7,
            "theta_pos": 0.09,
            "median": 1.0,
            "mad": 1.4826,
        },
        loo={
            "elpd_loo": -10.0,
            "se_elpd_loo": 1.0,
            "p_loo": 1.0,
            "se_p_loo": 0.5,
            "looic": 20.0,
            "se_looic": 2.0,
        },
        pointwise=np.full(observation_count, -2.0),
        pareto_k=np.linspace(0.1, 0.5, observation_count),
        warnings=["controlled sampler warning"],
    )


class CountingRunner:
    def __init__(self, fail_on_call: int | None = None):
        self.calls = 0
        self.fail_on_call = fail_on_call

    def __call__(self, scores, candidate, settings, seed=None):
        self.calls += 1
        if self.calls == self.fail_on_call:
            raise SamplerError("controlled sampler failure")
        return _fixed_fit(candidate, len(scores))


def _config(tmp_path: Path, **kwargs) -> _gmm_batch.BatchConfig:
    scores_path = tmp_path / "scores.tsv"
    meta_path = tmp_path / "metadata.tsv"
    scores_path.write_text("fixture\n")
    meta_path.write_text("fixture\n")
    options = {
        "scores_path": scores_path,
        "meta_path": meta_path,
        "input_format": "catalogue",
        "model": "flexible",
        "variants_per_batch": 10,
        "out": tmp_path / "out",
        "settings": SamplerSettings(memory_budget_mb=2048),
    }
    options.update(kwargs)
    return _gmm_batch.BatchConfig(**options)


def _prepared_factory(tmp_path: Path, monkeypatch, frames=None, counts=None):
    if frames is None:
        frames = {
            "urn:a": _scores("urn:a", [0.0, 1.0, 2.0]),
            "urn:b": _scores("urn:b", [0.0, 1.0, 2.0, 3.0]),
        }
    prepared = FakePreparedInputs(tmp_path, frames, counts)
    monkeypatch.setattr(_gmm_batch, "_prepare_inputs", lambda config: prepared)
    return prepared


def test_profile_defaults_and_config_validation(tmp_path):
    smoke = _gmm_batch.BatchConfig(profile="smoke")
    assert smoke.scores_path == _gmm_batch.SMOKE_SCORES.resolve()
    assert smoke.meta_path == _gmm_batch.SMOKE_METADATA.resolve()
    assert smoke.max_studies == 1
    assert smoke.max_study_rows == 500
    assert smoke.settings == SamplerSettings(
        chains=2,
        parallel_chains=1,
        iter_warmup=200,
        iter_sampling=200,
        seed=None,
        memory_budget_mb=2048,
        max_fit_rows=500,
    )
    production = _gmm_batch.BatchConfig()
    assert production.scores_path == _gmm_batch.PRODUCTION_SCORES.resolve()
    assert (
        production.output_dir
        == _gmm_batch.REPOSITORY_ROOT / "intermediates/maves/modes"
    )

    with pytest.raises(ValueError, match="legacy input requires explicit"):
        _gmm_batch.BatchConfig(input_format="legacy")
    with pytest.raises(ValueError, match="nonnegative integer"):
        _gmm_batch.BatchConfig(index=-1)
    with pytest.raises(ValueError, match="at most one study"):
        _gmm_batch.BatchConfig(profile="smoke", max_studies=2)
    with pytest.raises(ValueError, match="at most 500"):
        _gmm_batch.BatchConfig(profile="smoke", max_study_rows=501)
    with pytest.raises(ValueError, match="memory_budget_mb cannot exceed"):
        _gmm_batch.BatchConfig(
            profile="smoke", settings=SamplerSettings(memory_budget_mb=4096)
        )
    with pytest.raises(ValueError, match="production cap of 256000"):
        _gmm_batch.BatchConfig(settings=SamplerSettings(max_fit_rows=256_001))


def test_list_batches_counts_without_creating_outputs_or_running_sampler(
    tmp_path, monkeypatch
):
    _prepared_factory(tmp_path, monkeypatch)
    config = _config(tmp_path, index=0, list_batches=True)
    summary = _gmm_batch.run_batch(
        config,
        runner=lambda *args, **kwargs: pytest.fail("sampler must not run for listing"),
    )
    assert summary.list_batches
    assert summary.assignments == ((1, "urn:b", 4), (1, "urn:a", 3))
    assert summary.processed_study_count == 0
    assert summary.output_paths == {}
    assert not config.output_dir.exists()


def test_run_batch_streams_six_tables_qc_and_mixed_failure_placeholders(
    tmp_path, monkeypatch
):
    _prepared_factory(tmp_path, monkeypatch)
    config = _config(tmp_path, index=0)
    runner = CountingRunner(fail_on_call=2)

    summary = _gmm_batch.run_batch(config, runner=runner)

    assert summary.processed_study_count == 2
    assert summary.successful_study_count == 1
    assert summary.failed_study_count == 1
    assert summary.score_rows_written == 7
    assert summary.selected_study_ids == ("urn:b", "urn:a")
    assert summary.failures[0].study_id == "urn:a"
    expected = family_schemas("flexible", ("dataset_id", "source_row"))
    for table, path in summary.output_paths.items():
        if table in expected:
            with path.open("r", encoding="utf-8", newline="") as stream:
                assert (
                    tuple(next(csv.reader(stream, delimiter="\t"))) == expected[table]
                )
    score_text = summary.output_paths["scores"].read_text()
    assert "TRUE" in score_text
    assert "FALSE" not in score_text
    assert "True" not in score_text
    scores = pd.read_csv(
        summary.output_paths["scores"], sep="\t", keep_default_na=False
    )
    assert scores.shape[0] == 7
    assert scores.loc[scores["top_model"] == "TRUE", "source_row"].tolist() == [
        1,
        2,
        3,
        4,
    ]
    failed_scores = scores.loc[scores["model"] == "NA"]
    assert failed_scores["s"].tolist() == [0.0, 1.0, 2.0]
    assert failed_scores["top_model"].tolist() == ["NA"] * 3

    qc_dir = config.output_dir / "qc" / "batch0"
    diagnostics = pd.read_csv(qc_dir / "study_diagnostics.tsv", sep="\t")
    assert diagnostics["eligible_rows"].tolist() == [4, 3]
    assert diagnostics["selected_rows"].tolist() == [4, 3]
    assert diagnostics["fit_rows"].tolist() == [4, 3]
    assert diagnostics["invalid_rows"].tolist() == [0, 0]
    assert diagnostics["success"].astype(str).str.upper().tolist() == ["TRUE", "FALSE"]
    for table in ("densities", "params", "posterior", "fit_summary", "loo"):
        frame = pd.read_csv(summary.output_paths[table], sep="\t")
        failed = frame.loc[frame["model"].isna()]
        assert failed["score_urn"].tolist() == ["urn:a"]
        assert failed["model"].isna().all()
    assert (qc_dir / "eligibility.tsv").is_file()
    assert (qc_dir / "exclusions.tsv").is_file()
    assert summary.output_paths["study_diagnostics"] == qc_dir / "study_diagnostics.tsv"


def test_smoke_qc_records_selected_and_fit_source_identities(tmp_path, monkeypatch):
    frames = {"urn:smoke": _scores("urn:smoke", [0.0, 1.0, 2.0])}
    _prepared_factory(tmp_path, monkeypatch, frames, counts={"urn:smoke": 6})
    config = _config(
        tmp_path,
        profile="smoke",
        settings=None,
        max_studies=1,
        max_study_rows=3,
        model="flexible",
    )
    summary = _gmm_batch.run_batch(config, runner=CountingRunner())
    qc_dir = config.output_dir / "qc" / "batch0"
    identities = pd.read_csv(qc_dir / "smoke_selected_rows.tsv", sep="\t")
    assert len(identities) == 3
    assert identities["source_row"].tolist() == [1, 2, 3]
    assert identities["fit_sample"].all()
    assert summary.profile == "smoke"


def test_preflight_rejects_over_budget_before_output_creation(tmp_path, monkeypatch):
    _prepared_factory(tmp_path, monkeypatch)
    config = _config(
        tmp_path,
        settings=SamplerSettings(memory_budget_mb=1),
    )
    with pytest.raises(MemoryError, match="exceeding the 1 MiB budget"):
        _gmm_batch.run_batch(config, runner=CountingRunner())
    assert not config.output_dir.exists()


def test_stage_write_failure_preserves_previous_outputs(tmp_path, monkeypatch):
    _prepared_factory(tmp_path, monkeypatch)
    config = _config(tmp_path)
    config.output_dir.mkdir(parents=True)
    previous = config.output_dir / "score0.tsv"
    previous.write_text("previous complete output\n")
    original_append = _gmm_batch._append_frame

    def fail_during_score_write(frame, path, columns):
        if Path(path).name == "score0.tsv" and not frame.empty:
            raise OSError("controlled disk-full failure")
        return original_append(frame, path, columns)

    monkeypatch.setattr(_gmm_batch, "_append_frame", fail_during_score_write)
    with pytest.raises(OSError, match="controlled disk-full"):
        _gmm_batch.run_batch(config, runner=CountingRunner())
    assert previous.read_text() == "previous complete output\n"


def test_all_study_failures_still_write_stable_headers(tmp_path, monkeypatch):
    _prepared_factory(tmp_path, monkeypatch)
    config = _config(tmp_path)

    summary = _gmm_batch.run_batch(
        config,
        runner=lambda *args, **kwargs: (_ for _ in ()).throw(
            SamplerError("all candidates failed")
        ),
    )
    assert summary.failed_study_count == 2
    expected = family_schemas("flexible", ("dataset_id", "source_row"))
    for table, columns in expected.items():
        frame = pd.read_csv(summary.output_paths[table], sep="\t")
        assert tuple(frame.columns) == columns
        assert len(frame) == (7 if table == "scores" else 2)
        if table != "scores":
            assert frame["score_urn"].tolist() == ["urn:b", "urn:a"]
            assert frame["model"].isna().all()


def test_failed_sampler_warnings_reach_qc_with_missing_fitted_outputs(
    tmp_path, monkeypatch
):
    _prepared_factory(
        tmp_path,
        monkeypatch,
        frames={"urn:a": _scores("urn:a", [0.0, 1.0, 2.0])},
    )
    config = _config(tmp_path)

    def fail_with_warning(scores, candidate, settings, seed=None):
        raise SamplerError(
            "LOO relative efficiency failed",
            candidate=candidate,
            warnings=["divergent transitions before LOO failure"],
        )

    summary = _gmm_batch.run_batch(config, runner=fail_with_warning)

    qc = pd.read_csv(summary.output_paths["study_diagnostics"], sep="\t")
    assert summary.failed_study_count == 1
    assert "flexible candidate failed" in qc.loc[0, "failure_reason"]
    assert json.loads(qc.loc[0, "candidate_warnings"]) == {
        "flexible": ["divergent transitions before LOO failure"]
    }
    for table in ("scores", "densities", "params", "posterior", "fit_summary", "loo"):
        frame = pd.read_csv(summary.output_paths[table], sep="\t")
        if table == "scores":
            fitted_columns = ["w", "mode_density", "mode_sd", "model", "top_model"]
            assert frame[fitted_columns].isna().all().all()
        else:
            assert frame["model"].isna().all()
            assert frame.drop(columns=["score_urn", "model"]).isna().all().all()


def test_metadata_eligible_study_with_no_eligible_rows_keeps_qc_and_sentinels(
    tmp_path,
):
    scores_path = tmp_path / "scores.tsv"
    meta_path = tmp_path / "metadata.tsv"
    pd.DataFrame(
        {
            "dataset_id": ["urn:zero", "urn:zero"],
            "source_row": [1, 2],
            "hgvs_nt": [pd.NA, pd.NA],
            "hgvs_pro": ["p.Ala1Val", pd.NA],
            "score": [pd.NA, 1.5],
        }
    ).to_csv(scores_path, sep="\t", index=False, na_rep="NA")
    pd.DataFrame(
        {
            "dataset_id": ["urn:zero"],
            "meta_study": ["FALSE"],
            "analysis_types": ['["maves"]'],
            "target_name": ["TEST"],
            "target_category": ["protein_coding"],
            "taxid": ["9606"],
        }
    ).to_csv(meta_path, sep="\t", index=False)
    config = _gmm_batch.BatchConfig(
        scores_path=scores_path,
        meta_path=meta_path,
        model="flexible",
        out=tmp_path / "out",
        settings=SamplerSettings(memory_budget_mb=2048),
    )

    summary = _gmm_batch.run_batch(
        config,
        runner=lambda *args, **kwargs: pytest.fail(
            "zero eligible rows must fail before invoking the sampler"
        ),
    )

    assert summary.assignments == ((1, "urn:zero", 0),)
    assert summary.processed_study_count == 1
    assert summary.failed_study_count == 1
    assert summary.score_rows_written == 0
    score_frame = pd.read_csv(summary.output_paths["scores"], sep="\t")
    assert score_frame.empty

    for table in ("densities", "params", "posterior", "fit_summary", "loo"):
        frame = pd.read_csv(summary.output_paths[table], sep="\t")
        assert frame["score_urn"].tolist() == ["urn:zero"]
        assert frame["model"].isna().all()

    qc_dir = config.output_dir / "qc" / "batch0"
    diagnostics = pd.read_csv(qc_dir / "study_diagnostics.tsv", sep="\t")
    assert diagnostics.loc[0, "input_rows"] == 2
    assert diagnostics.loc[0, "eligible_rows"] == 0
    assert diagnostics.loc[0, "selected_rows"] == 0
    assert diagnostics.loc[0, "excluded_rows"] == 2
    exclusions = pd.read_csv(qc_dir / "exclusions.tsv", sep="\t")
    assert exclusions["reason"].tolist() == ["missing_score", "missing_hgvs_pro"]
