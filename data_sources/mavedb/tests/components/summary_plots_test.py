import sys
from types import ModuleType

import matplotlib
import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_rgba

matplotlib.use("Agg", force=True)

import matplotlib.pyplot as plt

from data_sources.mavedb.analysis.mave_summary.plots import (
    MUTS_GROUPED,
    _correlation_distances,
    _correlation_matrix,
    _draw_heatmap,
    _two_slope_norm,
    make_summary_plot,
)

URN = "urn:mavedb:target-1"


def _tables(fit_success: bool) -> dict[str, pd.DataFrame]:
    return {
        "meta": pd.DataFrame(
            [
                {
                    "score_urn": URN,
                    "target_name": "GENE1",
                    "identifier_uniprot": "P12345",
                    "organism": "Homo sapiens",
                    "n": 2,
                    "n_positions": 1,
                    "multiple_mutations": False,
                }
            ]
        ),
        "scores": pd.DataFrame(
            [
                {
                    "score_urn": URN,
                    "hgvs_pro": "p.Gly5Ala",
                    "s": 1.0,
                    "w": 0.5 if fit_success else np.nan,
                },
                {
                    "score_urn": URN,
                    "hgvs_pro": "p.Gly5Ter",
                    "s": -1.0,
                    "w": 0.1 if fit_success else np.nan,
                },
            ]
        ),
        "singles": pd.DataFrame(
            [
                {
                    "score_urn": URN,
                    "position": 5,
                    "wt": "G",
                    "mut": "A",
                    "s": 1.0,
                    "w": 0.5,
                },
                {
                    "score_urn": URN,
                    "position": 5,
                    "wt": "G",
                    "mut": "stop",
                    "s": -1.0,
                    "w": 0.1,
                },
            ]
        ),
        "density": pd.DataFrame(columns=["score_urn", "name", "mode", "x", "density"]),
        "posterior": pd.DataFrame(columns=["score_urn", "iteration", "chain", "draw"]),
        "fit_summary": pd.DataFrame(
            [
                {"score_urn": URN, "top_model": True, "variable": "beta", "rhat": 1.01},
                {
                    "score_urn": URN,
                    "top_model": False,
                    "variable": "delta",
                    "rhat": 2.0,
                },
            ]
        ),
        "params": pd.DataFrame(
            [
                {"score_urn": URN, "top_model": True, "median": 0.2, "mad": 0.1},
                {"score_urn": URN, "top_model": False, "median": 9.0, "mad": 9.0},
            ]
        ),
        "loo": pd.DataFrame(columns=["score_urn", "model", "elpd_loo", "se_elpd_loo"]),
    }


def test_heatmap_uses_mutation_order_values_and_wild_type_outline():
    fig = plt.figure(figsize=(5, 4))
    grid = fig.add_gridspec(1, 1)
    singles = pd.DataFrame(
        [
            {"position": 12, "wt": "G", "mut": "A", "s": 2.0, "w": 1.5},
            {"position": 13, "wt": "G", "mut": "stop", "s": np.nan, "w": np.nan},
        ]
    )

    _draw_heatmap(fig, grid[0], singles, standardised=False)
    ax = fig.axes[0]
    assert [label.get_text() for label in ax.get_yticklabels()] == list(MUTS_GROUPED)

    mutation_index = MUTS_GROUPED.index("A")
    filled = next(
        patch
        for patch in ax.patches
        if patch.get_x() == 11.5 and patch.get_y() == mutation_index - 0.5
    )
    assert filled.get_facecolor() != to_rgba("#e5e5e5")

    wt_index = MUTS_GROUPED.index("G")
    outline = next(
        patch
        for patch in ax.patches
        if patch.get_x() == 11.5 and patch.get_y() == wt_index - 0.5
    )
    assert outline.get_fill() is False
    assert outline.get_edgecolor() == to_rgba("black")

    missing_index = MUTS_GROUPED.index("stop")
    missing = next(
        patch
        for patch in ax.patches
        if patch.get_x() == 12.5 and patch.get_y() == missing_index - 0.5
    )
    assert missing.get_facecolor() == to_rgba("#e5e5e5")
    plt.close(fig)


def test_multistrip_heatmap_keeps_100_position_width_for_partial_last_strip():
    fig = plt.figure(figsize=(5, 6))
    grid = fig.add_gridspec(1, 1)
    singles = pd.DataFrame(
        [
            {"position": position, "wt": "G", "mut": "A", "s": 1.0, "w": 1.0}
            for position in range(1, 206)
        ]
    )

    _draw_heatmap(fig, grid[0], singles, standardised=False)
    final_strip = fig.axes[2]
    x_min, x_max = final_strip.get_xlim()
    mutant_row = MUTS_GROUPED.index("A") - 0.5
    mutant_cells = [
        patch for patch in final_strip.patches if patch.get_y() == mutant_row
    ]
    final_ticks = [label.get_text() for label in final_strip.get_xticklabels()]

    assert x_max - x_min == pytest.approx(100.0)
    assert min(patch.get_x() for patch in mutant_cells) == pytest.approx(x_min)
    filled_end = max(patch.get_x() + patch.get_width() for patch in mutant_cells)
    assert (filled_end - x_min) / (x_max - x_min) == pytest.approx(0.05)
    assert final_ticks[0] == "201"
    assert final_ticks[-1] == "300"
    assert all(
        any(label.get_text() for label in ax.get_xticklabels()) for ax in fig.axes[:3]
    )
    plt.close(fig)


def test_correlation_averages_duplicate_variants_before_pairwise_pearson():
    meta = pd.DataFrame(
        [
            {"score_urn": URN, "target_name": "GENE1", "identifier_uniprot": "P12345"},
            {
                "score_urn": "urn:mavedb:related-1",
                "target_name": "GENE1",
                "identifier_uniprot": "P99999",
            },
        ]
    )
    scores = pd.DataFrame(
        [
            {"score_urn": URN, "hgvs_pro": "p.Gly5Ala", "s": 1.0, "w": 2.0},
            {"score_urn": URN, "hgvs_pro": "p.Gly5Ala", "s": 3.0, "w": 4.0},
            {"score_urn": URN, "hgvs_pro": "p.Gly6Ala", "s": 4.0, "w": 6.0},
            {"score_urn": URN, "hgvs_pro": "p.Gly7Ala", "s": 6.0, "w": 8.0},
            {
                "score_urn": "urn:mavedb:related-1",
                "hgvs_pro": "p.Gly5Ala",
                "s": 2.0,
                "w": 2.0,
            },
            {
                "score_urn": "urn:mavedb:related-1",
                "hgvs_pro": "p.Gly6Ala",
                "s": 5.0,
                "w": 5.0,
            },
            {
                "score_urn": "urn:mavedb:related-1",
                "hgvs_pro": "p.Gly7Ala",
                "s": 8.0,
                "w": 8.0,
            },
        ]
    )

    matrix, message = _correlation_matrix(scores, meta, URN, "s")

    assert message is None
    assert matrix is not None
    assert matrix.loc["target-1", "related-1"] == pytest.approx(1.0)


def test_correlation_row_distances_use_pairwise_complete_coordinates():
    correlations = pd.DataFrame(
        [[1.0, 0.0, np.nan], [0.0, 1.0, 0.0], [np.nan, 0.0, 1.0]],
        index=["a", "b", "c"],
        columns=["a", "b", "c"],
    )

    distances = _correlation_distances(correlations)

    # Rows a and b overlap in two of three coordinates. R's dist() scales
    # their squared distance by 3 / 2 instead of treating the missing value as 0.
    assert distances[0, 1] == pytest.approx(np.sqrt(3.0))
    assert distances[0, 2] == pytest.approx(0.0)
    assert distances[1, 2] == pytest.approx(np.sqrt(3.0))


def test_diverging_scale_is_symmetric_around_its_midpoint():
    norm = _two_slope_norm(np.array([0.7, 1.1]), center=1.0)

    assert norm.vmin == pytest.approx(0.7)
    assert norm.vmax == pytest.approx(1.3)
    assert norm(0.7) == pytest.approx(0.0)
    assert norm(1.3) == pytest.approx(1.0)


def test_failed_report_has_heatmap_distribution_and_correlation_placeholder():
    fig = make_summary_plot(URN, _tables(fit_success=False))
    axes = fig.axes
    axis_titles = [ax.get_title() for ax in axes]
    axis_text = " ".join(text.get_text() for ax in axes for text in ax.texts)
    fig_text = " ".join(text.get_text() for text in fig.texts)

    assert fig.get_size_inches()[0] == pytest.approx(30 / 2.54)
    assert "Experimental Scores" in axis_titles
    assert any(ax.get_xlabel() == "Experimental Score (s)" for ax in axes)
    assert "No other studies on this gene" in axis_text
    assert "Target: GENE1" in fig_text
    assert "GMM Fit Failed" in fig_text
    plt.close(fig)


def test_success_report_calls_diagnostics_with_top_model_rows(monkeypatch):
    calls = {}
    diagnostics = ModuleType(
        "data_sources.mavedb.analysis.mave_summary.diagnostic_plots"
    )

    def draw_transform(fig, subspec, scores, density):
        calls["transform"] = (len(scores), len(density))
        fig.add_subplot(subspec).set_title("Transform diagnostic")

    def draw_posterior(fig, subspec, posterior, fit_summary, params):
        calls["posterior"] = (len(fit_summary), len(params))
        fig.add_subplot(subspec).set_title("Posterior diagnostic")

    def draw_loo(ax, loo):
        calls["loo"] = len(loo)
        ax.set_title("LOO diagnostic")

    diagnostics.draw_transform = draw_transform
    diagnostics.draw_posterior = draw_posterior
    diagnostics.draw_loo = draw_loo
    monkeypatch.setitem(
        sys.modules,
        "data_sources.mavedb.analysis.mave_summary.diagnostic_plots",
        diagnostics,
    )

    fig = make_summary_plot(URN, _tables(fit_success=True))
    axis_titles = [ax.get_title() for ax in fig.axes]
    fig_text = " ".join(text.get_text() for text in fig.texts)

    assert calls == {"transform": (2, 0), "posterior": (1, 1), "loo": 0}
    assert "Standardised Scores" in axis_titles
    assert "Transform diagnostic" in axis_titles
    assert "Posterior diagnostic" in axis_titles
    assert "LOO diagnostic" in axis_titles
    assert "GMM Fit: Median = 0.2, MAD = 0.1" in fig_text
    plt.close(fig)
