from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[4]
MAVEDB_ROOT = REPO_ROOT / "data_sources" / "mavedb"
sys.path.insert(0, str(REPO_ROOT))

from data_sources.mavedb.analysis.mave_summary import data as data_module
from data_sources.mavedb.analysis.mave_summary.data import (
    TableDataError,
    load_native_tables,
    load_tables,
)

CLI = MAVEDB_ROOT / "scripts" / "summary_plot_batch.py"
sys.path.insert(0, str(MAVEDB_ROOT / "scripts"))
import summary_plot_batch as cli_module


def _write_dataset(
    data_root: Path,
    model: str,
    urn_count: int,
    *,
    related_pair: tuple[int, int] | None = None,
    fit_success: tuple[bool, bool] = (True, False),
) -> list[str]:
    urns = [f"urn:mavedb:study-{number}" for number in range(urn_count)]
    meta_rows = []
    for number, urn in enumerate(urns):
        target = f"Target {number}"
        uniprot = f"P{number:05d}"
        if related_pair and number == related_pair[1]:
            related_number = related_pair[0]
            target = f"Target {related_number}"
            uniprot = f"P{related_number:05d}"
        meta_rows.append(
            {
                "score_urn": urn,
                "target_name": target,
                "identifier_uniprot": uniprot,
                "organism": "NULL" if number == 0 else "Homo sapiens",
                "n": 10,
                "n_positions": 1,
                "multiple_mutations": False,
            }
        )

    gmm_root = data_root / "maves" / f"gmm_{model}"
    gmm_root.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(meta_rows).to_csv(
        data_root / "maves" / "meta.tsv", sep="\t", index=False
    )

    score_rows = []
    singles_rows = []
    density_rows = []
    posterior_rows = []
    fit_rows = []
    params_rows = []
    loo_rows = []
    for number, urn in enumerate(urns):
        score_rows.append(
            {
                "score_urn": urn,
                "hgvs_pro": f"p.Gly1Ala-{number}",
                "s": -0.5 if number % 2 else 0.5,
                "w": 1.0 if number == 0 else float("nan"),
            }
        )
        singles_rows.append(
            {
                "score_urn": urn,
                "position": 1,
                "wt": "G",
                "mut": "A",
                "s": 0.5,
                "w": 1.0,
            }
        )
        density_rows.append(
            {
                "score_urn": urn,
                "name": "s",
                "mode": "neut",
                "x": 0.0,
                "density": 1.0,
            }
        )
        posterior_rows.append(
            {
                "score_urn": urn,
                "iteration": 1,
                "chain": 1,
                "draw": 1,
                "beta": 1.0,
            }
        )
        success = fit_success[number] if number < len(fit_success) else False
        fit_rows.append(
            {
                "score_urn": urn,
                "model": "neut",
                "top_model": "TRUE" if success else "FALSE",
                "variable": "beta",
                "rhat": 1.0,
            }
        )
        params_rows.append(
            {
                "score_urn": urn,
                "model": "neut",
                "top_model": "1" if success else "0",
                "median": 0.0,
                "mad": 1.0,
            }
        )
        loo_rows.append(
            {
                "score_urn": urn,
                "model": "neut",
                "elpd_loo": -1.0,
                "se_elpd_loo": 0.1,
            }
        )

    tables = {
        "scores": score_rows,
        "singles": singles_rows,
        "density": density_rows,
        "posterior": posterior_rows,
        "fit_summary": fit_rows,
        "params": params_rows,
        "loo": loo_rows,
    }
    for name, rows in tables.items():
        pd.DataFrame(rows).to_csv(gmm_root / f"{name}.tsv", sep="\t", index=False)
    return urns


def _write_canonical_metadata(path: Path, records: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for record in records:
        rows.append(
            {
                "dataset_id": record["dataset_id"],
                "experiment_id": "urn:mavedb:experiment-a",
                "experiment_set_id": "urn:mavedb:experiment-set-a",
                "primary_analysis": "maves",
                "target_name": record.get("target_name", '["GENE"]'),
                "identifier_uniprot": record.get("identifier_uniprot", '["P12345"]'),
                "organism": record.get("organism", '["Homo sapiens"]'),
                "n_analyzed_variants": record.get("n_analyzed_variants", 4),
                "n_positions": record.get("n_positions", 2),
                "multiple_mutations": record.get("multiple_mutations", "TRUE"),
                "single_mutations": record.get("single_mutations", "TRUE"),
                "offset_uniprot": record.get("offset_uniprot", "2"),
            }
        )
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def _write_native_batch(
    gmm_dir: Path,
    index: int,
    studies: list[dict[str, object]],
    *,
    model: str = "modes",
) -> None:
    from data_sources.mavedb.analysis.gmm import family_schemas

    schemas = family_schemas(model, ("dataset_id", "source_row"))
    candidate_models = ["ko", "neut"] if model == "modes" else ["flexible"]
    output_rows: dict[str, list[dict[str, object]]] = {name: [] for name in schemas}

    for study in studies:
        score_urn = str(study["dataset_id"])
        is_success = bool(study.get("success", True))
        variants = study.get(
            "variants",
            [
                {"hgvs_pro": "p.Gly1Ala", "s": 1.0, "w": 0.5},
                {"hgvs_pro": "p.Gly1Ala", "s": 3.0, "w": 1.5},
                {"hgvs_pro": "p.Val2Ter", "s": -1.0, "w": 0.25},
                {"hgvs_pro": "p.Gly1Ala;Arg2Asp", "s": 2.0, "w": 0.6},
            ],
        )

        if not is_success:
            for source_row, variant in enumerate(variants):
                output_rows["scores"].append(
                    {
                        "model": None,
                        "top_model": None,
                        "score_urn": score_urn,
                        "hgvs_nt": None,
                        "hgvs_pro": variant["hgvs_pro"],
                        "s": variant["s"],
                        "w": None,
                        "mode_density": None,
                        "mode_sd": None,
                        "dataset_id": score_urn,
                        "source_row": source_row,
                    }
                )
            for table_name, schema_name in (
                ("densities", "densities"),
                ("params", "params"),
                ("posterior", "posterior"),
                ("fit_summary", "fit_summary"),
                ("loo", "loo"),
            ):
                sentinel = {column: None for column in schemas[schema_name]}
                sentinel["score_urn"] = score_urn
                output_rows[table_name].append(sentinel)
            continue

        top_model = str(
            study.get("top_model", "neut" if model == "modes" else "flexible")
        )
        for candidate in candidate_models:
            top = candidate == top_model
            for source_row, variant in enumerate(variants):
                output_rows["scores"].append(
                    {
                        "model": candidate,
                        "top_model": top,
                        "score_urn": score_urn,
                        "hgvs_nt": None,
                        "hgvs_pro": variant["hgvs_pro"],
                        "s": variant["s"],
                        "w": variant["w"] if top else float(variant["w"]) * 0.5,
                        "mode_density": "neut",
                        "mode_sd": "neut",
                        "dataset_id": score_urn,
                        "source_row": source_row,
                    }
                )
            output_rows["densities"].append(
                {
                    "score_urn": score_urn,
                    "model": candidate,
                    "top_model": top,
                    "mode": "neut",
                    "name": "w",
                    "x": 0.5,
                    "density": 0.2,
                    "scaled_density": 0.5,
                }
            )
            params = {column: 0.0 for column in schemas["params"]}
            params.update(
                {
                    "score_urn": score_urn,
                    "model": candidate,
                    "top_model": top,
                    "median": 0.0,
                    "mad": 1.0,
                }
            )
            output_rows["params"].append(params)
            posterior = {column: 0.0 for column in schemas["posterior"]}
            posterior.update(
                {
                    "score_urn": score_urn,
                    "model": candidate,
                    "top_model": top,
                    "iteration": 1,
                    "chain": 1,
                    "draw": 1,
                    "beta": 1.0,
                }
            )
            output_rows["posterior"].append(posterior)
            summary = {column: 0.0 for column in schemas["fit_summary"]}
            summary.update(
                {
                    "score_urn": score_urn,
                    "model": candidate,
                    "top_model": top,
                    "variable": "beta",
                    "rhat": 1.0,
                }
            )
            output_rows["fit_summary"].append(summary)
            output_rows["loo"].append(
                {
                    "score_urn": score_urn,
                    "model": candidate,
                    "elpd_loo": -1.0,
                    "se_elpd_loo": 0.1,
                }
            )

    gmm_dir.mkdir(parents=True, exist_ok=True)
    filenames = {
        "scores": f"score{index}.tsv",
        "densities": f"density{index}.tsv",
        "params": f"fitted_params{index}.tsv",
        "posterior": f"posterior{index}.tsv",
        "fit_summary": f"fit_summary{index}.tsv",
        "loo": f"loo{index}.tsv",
    }
    for table_name, filename in filenames.items():
        pd.DataFrame(output_rows[table_name]).reindex(
            columns=schemas[table_name]
        ).to_csv(gmm_dir / filename, sep="\t", index=False)


def _plot_environment(tmp_path: Path) -> dict[str, str]:
    environment = os.environ.copy()
    environment["MPLCONFIGDIR"] = str(tmp_path / "mpl-cache")
    return environment


def _run_cli(
    tmp_path: Path,
    data_root: Path | None,
    *arguments: str,
    environment: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    command = [sys.executable, str(CLI)]
    if data_root is not None:
        command.extend(["--data-root", str(data_root)])
    command.extend(["--out", str(tmp_path / "figures"), *arguments])
    return subprocess.run(
        command,
        cwd=tmp_path,
        env=environment,
        check=False,
        capture_output=True,
        text=True,
    )


@pytest.mark.parametrize(
    ("urn_count", "index", "expected_count"),
    [
        (99, 1, 99),
        (99, 2, 0),
        (100, 1, 100),
        (100, 2, 0),
        (101, 1, 100),
        (101, 2, 1),
        (200, 2, 100),
        (201, 2, 100),
        (201, 3, 1),
    ],
)
def test_batches_are_non_overlapping_and_1_based(
    tmp_path: Path, urn_count: int, index: int, expected_count: int
) -> None:
    _write_dataset(tmp_path / "data", "modes", urn_count)

    _, urns = load_tables(tmp_path / "data", "modes", index=index)

    start = (index - 1) * 100
    assert len(urns) == expected_count
    assert urns == [
        f"urn:mavedb:study-{number}"
        for number in range(start, min(start + 100, urn_count))
    ]


def test_scores_include_related_urns_outside_selected_batch(tmp_path: Path) -> None:
    _write_dataset(
        tmp_path / "data",
        "modes",
        102,
        related_pair=(0, 100),
    )

    tables, urns = load_tables(tmp_path / "data", "modes", index=1)

    assert len(urns) == 100
    score_urns = set(tables["scores"]["score_urn"].dropna())
    assert "urn:mavedb:study-0" in score_urns
    assert "urn:mavedb:study-100" in score_urns
    assert "urn:mavedb:study-101" not in score_urns
    assert set(tables["singles"]["score_urn"].dropna()) == set(urns)


def test_loader_preserves_readr_na_and_normalizes_booleans(tmp_path: Path) -> None:
    _write_dataset(tmp_path / "data", "modes", 2)

    tables, _ = load_tables(tmp_path / "data", "modes")

    assert tables["meta"].loc[0, "organism"] == "NULL"
    assert str(tables["meta"]["score_urn"].dtype) == "string"
    assert str(tables["fit_summary"]["top_model"].dtype) == "boolean"
    assert tables["fit_summary"]["top_model"].tolist() == [True, False]
    assert tables["params"]["top_model"].tolist() == [True, False]
    assert str(tables["singles"]["position"].dtype) == "Int64"


def test_chunked_reader_handles_integers_then_decimals_and_mixed_tokens(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    urn = _write_dataset(tmp_path / "data", "modes", 1)[0]
    monkeypatch.setattr(data_module, "_STREAM_CHUNK_ROWS", 125)
    gmm_root = tmp_path / "data" / "maves" / "gmm_modes"

    tokens = ["TRUE", "FALSE", "T", "F", "1", "0"]
    score_rows = [
        {
            "score_urn": urn,
            "hgvs_pro": f"p.Gly1Ala-{number}",
            "s": number if number < 1_000 else 1_000.5,
            "w": 1,
            "mode_density": "" if number < 1_000 else "neut",
        }
        for number in range(1_001)
    ]
    pd.DataFrame(score_rows).to_csv(gmm_root / "scores.tsv", sep="\t", index=False)

    for table_name in ("fit_summary", "params"):
        rows = []
        for number in range(1_001):
            row = {
                "score_urn": urn,
                "model": "neut",
                "top_model": tokens[number % len(tokens)],
            }
            if table_name == "fit_summary":
                row.update({"variable": "beta", "rhat": 1.0})
            else:
                row.update({"median": 0.0, "mad": 1.0})
            rows.append(row)
        pd.DataFrame(rows).to_csv(gmm_root / f"{table_name}.tsv", sep="\t", index=False)

    tables, urns = load_tables(tmp_path / "data", "modes")

    assert urns == [urn]
    assert tables["scores"]["s"].dtype == "float64"
    assert tables["scores"].iloc[-1]["s"] == 1_000.5
    assert tables["scores"]["mode_density"].iloc[:1_000].isna().all()
    assert tables["scores"]["mode_density"].iloc[-1] == "neut"
    expected = [token in {"TRUE", "T", "1"} for token in tokens]
    assert tables["fit_summary"]["top_model"].tolist() == (
        expected * (1_001 // len(expected)) + expected[: 1_001 % len(expected)]
    )
    assert (
        tables["params"]["top_model"].tolist()
        == tables["fit_summary"]["top_model"].tolist()
    )


@pytest.mark.parametrize("model", ["modes", "flexible"])
def test_native_adapter_filters_candidates_and_normalizes_metadata(
    tmp_path: Path, model: str
) -> None:
    gmm_dir = tmp_path / "native-gmm"
    metadata_path = tmp_path / "metadata.tsv"
    study_a = "urn:mavedb:native-a"
    study_b = "urn:mavedb:native-b"
    study_ambiguous = "urn:mavedb:native-multi"
    study_empty_failure = "urn:mavedb:native-empty-failure"
    _write_canonical_metadata(
        metadata_path,
        [
            {
                "dataset_id": study_a,
                "target_name": '["GENE1"]',
                "identifier_uniprot": '["P12345"]',
                "n_analyzed_variants": 4,
                "n_positions": 2,
                "multiple_mutations": "TRUE",
                "single_mutations": "TRUE",
                "offset_uniprot": "2",
            },
            {
                "dataset_id": study_b,
                "target_name": '["GENE1"]',
                "identifier_uniprot": '["P12345"]',
                "offset_uniprot": "0",
            },
            {
                "dataset_id": study_ambiguous,
                "target_name": '["GENE1", "GENE2"]',
                "identifier_uniprot": '["P12345"]',
                "offset_uniprot": "99",
            },
            {
                "dataset_id": study_empty_failure,
                "target_name": '["FAILED"]',
                "identifier_uniprot": '["P99999"]',
                "offset_uniprot": "",
            },
        ],
    )
    expected_top_model = "neut" if model == "modes" else "flexible"
    expected_loo_models = {"ko", "neut"} if model == "modes" else {"flexible"}
    _write_native_batch(
        gmm_dir,
        0,
        [
            {"dataset_id": study_a, "success": True},
            {"dataset_id": study_ambiguous, "success": True},
            {"dataset_id": study_empty_failure, "success": False, "variants": []},
        ],
        model=model,
    )
    _write_native_batch(
        gmm_dir, 7, [{"dataset_id": study_b, "success": True}], model=model
    )

    tables, urns = load_native_tables(
        gmm_dir, metadata_path, model, index=1, batch_size=1
    )

    assert urns == [study_a]
    assert set(tables["scores"]["score_urn"].dropna()) == {study_a, study_b}
    assert set(tables["scores"]["model"].dropna()) == {expected_top_model}
    assert (
        tables["scores"]
        .loc[tables["scores"]["score_urn"].eq(study_a), "top_model"]
        .all()
    )
    for name in ("density", "posterior", "fit_summary", "params"):
        assert set(tables[name]["score_urn"].dropna()) == {study_a}
        assert set(tables[name]["model"].dropna()) == {expected_top_model}
    assert set(tables["loo"]["model"].dropna()) == expected_loo_models
    assert set(tables["loo"]["score_urn"].dropna()) == {study_a}

    selected_meta = tables["meta"].set_index("score_urn")
    assert selected_meta.loc[study_a, "target_name"] == "GENE1"
    assert selected_meta.loc[study_a, "identifier_uniprot"] == "P12345"
    assert selected_meta.loc[study_a, "n"] == 4
    assert bool(selected_meta.loc[study_a, "multiple_mutations"])
    assert bool(selected_meta.loc[study_a, "single_mutations"])
    assert bool(selected_meta.loc[study_ambiguous, "target_is_multi"])
    assert pd.isna(selected_meta.loc[study_ambiguous, "target_name"])
    assert pd.isna(selected_meta.loc[study_ambiguous, "identifier_uniprot"])
    assert pd.isna(selected_meta.loc[study_ambiguous, "offset_uniprot"])

    singles = tables["singles"].set_index(["position", "wt", "mut"])
    assert singles.loc[(3.0, "G", "A"), "n"] == 2
    assert singles.loc[(3.0, "G", "A"), "s"] == 2.0
    assert singles.loc[(3.0, "G", "A"), "w"] == 1.0
    assert singles.loc[(4.0, "V", "stop"), "s"] == -1.0
    assert not tables["singles"]["mut"].eq("Asp").any()


@pytest.mark.parametrize("model", ["modes", "flexible"])
def test_native_failed_rows_and_zero_score_sentinel_are_retained(
    tmp_path: Path, model: str
) -> None:
    gmm_dir = tmp_path / "native-gmm"
    metadata_path = tmp_path / "metadata.tsv"
    failed = "urn:mavedb:native-failed"
    empty_failure = "urn:mavedb:native-zero-score-failure"
    _write_canonical_metadata(
        metadata_path,
        [
            {
                "dataset_id": failed,
                "target_name": "Failed",
                "identifier_uniprot": '["P00001"]',
                "offset_uniprot": "",
            },
            {
                "dataset_id": empty_failure,
                "target_name": "Empty failure",
                "identifier_uniprot": '["P00002"]',
                "offset_uniprot": "",
            },
        ],
    )
    _write_native_batch(
        gmm_dir,
        5,
        [
            {
                "dataset_id": failed,
                "success": False,
                "variants": [{"hgvs_pro": "p.Ala5del", "s": 2.5, "w": None}],
            },
            {"dataset_id": empty_failure, "success": False, "variants": []},
        ],
        model=model,
    )

    tables, urns = load_native_tables(
        gmm_dir, metadata_path, model, index=1, batch_size=1
    )

    assert urns == [failed]
    assert tables["scores"]["model"].isna().all()
    assert tables["scores"]["top_model"].isna().all()
    assert tables["scores"]["s"].tolist() == [2.5]
    assert tables["scores"]["w"].isna().all()
    assert tables["singles"].loc[0, "position"] == 5
    assert tables["singles"].loc[0, "mut"] == "del"
    assert pd.isna(tables["singles"].loc[0, "w"])

    empty_tables, empty_urns = load_native_tables(
        gmm_dir, metadata_path, model, index=2, batch_size=1
    )
    assert empty_urns == [empty_failure]
    assert empty_tables["scores"].empty
    assert empty_tables["singles"].empty


def test_native_duplicate_studies_across_fitter_exports_fail(tmp_path: Path) -> None:
    gmm_dir = tmp_path / "native-gmm"
    metadata_path = tmp_path / "metadata.tsv"
    study = "urn:mavedb:duplicate"
    _write_canonical_metadata(metadata_path, [{"dataset_id": study}])
    _write_native_batch(gmm_dir, 0, [{"dataset_id": study}])
    _write_native_batch(gmm_dir, 1, [{"dataset_id": study}])

    with pytest.raises(TableDataError, match="appear in multiple GMM batch files"):
        load_native_tables(gmm_dir, metadata_path, "modes")


def test_native_model_family_must_match_export(tmp_path: Path) -> None:
    gmm_dir = tmp_path / "native-gmm"
    metadata_path = tmp_path / "metadata.tsv"
    study = "urn:mavedb:modes-only"
    _write_canonical_metadata(metadata_path, [{"dataset_id": study}])
    _write_native_batch(gmm_dir, 0, [{"dataset_id": study}], model="modes")

    with pytest.raises(TableDataError, match="incompatible with --model 'flexible'"):
        load_native_tables(gmm_dir, metadata_path, "flexible")


def test_cli_defaults_are_repository_relative() -> None:
    args = cli_module._build_parser().parse_args(["--gmm-dir", "/tmp/native-gmm"])

    assert args.meta == MAVEDB_ROOT / "output" / "processed" / "metadata.tsv"
    assert args.out == MAVEDB_ROOT / "output" / "figures"


@pytest.mark.parametrize("model", ["modes", "flexible"])
def test_cli_writes_pdfs_for_successful_and_failed_fits(
    tmp_path: Path, model: str
) -> None:
    urns = _write_dataset(tmp_path / "data", model, 2)

    result = _run_cli(
        tmp_path,
        tmp_path / "data",
        "--study_type",
        "maves",
        "--model",
        model,
        environment=_plot_environment(tmp_path),
    )

    output_root = tmp_path / "figures" / "maves" / f"studies_{model}"
    assert result.returncode == 0, result.stderr
    for urn in urns:
        pdf = output_root / (urn.replace(":", "_").replace("-", "_") + ".pdf")
        assert pdf.is_file()
        assert pdf.read_bytes().startswith(b"%PDF-")


def test_out_of_range_batch_exits_without_plotting(tmp_path: Path) -> None:
    _write_dataset(tmp_path / "data", "modes", 1)

    result = _run_cli(
        tmp_path,
        tmp_path / "data",
        "--model",
        "modes",
        "--index",
        "2",
        environment=_plot_environment(tmp_path),
    )

    assert result.returncode == 0, result.stderr
    assert "nothing to plot" in result.stderr.lower()


@pytest.mark.parametrize("study_type", ["mpras", "splicing"])
def test_unsupported_study_type_fails_before_reading_data(
    tmp_path: Path, study_type: str
) -> None:
    result = _run_cli(tmp_path, tmp_path / "missing-data", "--study_type", study_type)

    assert result.returncode != 0
    assert "not implemented" in result.stderr
    assert "Required input table" not in result.stderr


def test_missing_input_and_required_column_errors_are_clear(tmp_path: Path) -> None:
    missing = _run_cli(tmp_path, tmp_path / "missing-data")
    assert missing.returncode == 2
    assert "Required input table not found" in missing.stderr

    data_root = tmp_path / "data"
    _write_dataset(data_root, "modes", 1)
    scores_path = data_root / "maves" / "gmm_modes" / "scores.tsv"
    pd.DataFrame({"score_urn": ["urn:mavedb:study-0"]}).to_csv(
        scores_path, sep="\t", index=False
    )
    with pytest.raises(
        TableDataError, match=r"missing required column\(s\): hgvs_pro, s, w"
    ):
        load_tables(data_root, "modes")


def test_empty_input_table_has_path_in_error(tmp_path: Path) -> None:
    data_root = tmp_path / "data"
    _write_dataset(data_root, "modes", 1)
    scores_path = data_root / "maves" / "gmm_modes" / "scores.tsv"
    scores_path.write_text("", encoding="utf-8")

    with pytest.raises(TableDataError, match="Could not read TSV header") as error:
        load_tables(data_root, "modes")

    assert str(scores_path) in str(error.value)
    result = _run_cli(tmp_path, data_root)
    assert result.returncode == 2
    assert str(scores_path) in result.stderr
    assert "Traceback" not in result.stderr


def test_chunk_numeric_conversion_error_has_table_path(tmp_path: Path) -> None:
    data_root = tmp_path / "data"
    urn = _write_dataset(data_root, "modes", 1)[0]
    singles_path = data_root / "maves" / "gmm_modes" / "singles.tsv"
    singles = pd.DataFrame(
        {
            "score_urn": [urn] * 1_001,
            "position": [1] * 1_000 + ["not-a-position"],
            "wt": ["G"] * 1_001,
            "mut": ["A"] * 1_001,
            "s": [0.5] * 1_001,
            "w": [1.0] * 1_001,
        }
    )
    singles.to_csv(singles_path, sep="\t", index=False)

    with pytest.raises(TableDataError, match="Could not parse TSV table") as error:
        load_tables(data_root, "modes")

    assert str(singles_path) in str(error.value)
