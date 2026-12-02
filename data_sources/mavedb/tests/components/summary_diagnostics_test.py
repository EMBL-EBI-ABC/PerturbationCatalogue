from __future__ import annotations

import matplotlib

matplotlib.use("Agg", force=True)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.container import ErrorbarContainer

from data_sources.mavedb.analysis.mave_summary.diagnostic_plots import (
    CONTROL_COLORS,
    MODE_COLORS,
    RHAT_CMAP,
    RHAT_NORM,
    RHAT_MISSING_COLOR,
    _control_type,
    draw_loo,
    draw_posterior,
    draw_transform,
)


def test_transform_scales_each_panel_globally_and_draws_controls() -> None:
    controls = [
        "p.=",
        "_wt",
        "p.(=)",
        "_sy",
        "p.Arg42Arg",
        "p.Arg123Ter",
        "p.Arg7Ter",
        "p.Ala12*",
        "p.Ala12Val",
        None,
    ]
    scores = pd.DataFrame(
        {
            "s": [0.30, 0.30, 0.30, 0.30, 0.30, 0.30, 0.30, 0.30, 0.30, np.nan]
            + [0.30] * 5,
            "w": [0.5] * 15,
            "mode_density": ["ko"] * 10 + ["del"] * 5,
            "hgvs_pro": controls + [None] * 5,
        }
    )
    density = pd.DataFrame(
        [
            ("w", "ko", 0.5, 10.0),
            ("w", "ko", 0.6, 5.0),
            ("w", "del", 0.5, 2.0),
            ("w", "del", 0.6, 1.0),
            ("s", "ko", 0.295, 10.0),
            ("s", "ko", 0.305, 5.0),
            ("s", "del", 0.295, 2.0),
            ("s", "del", 0.305, 1.0),
            # Out-of-panel density must not set the visible s-density scale.
            ("s", "ko", 10.0, 1000.0),
        ],
        columns=["name", "mode", "x", "density"],
    )

    fig = plt.figure(figsize=(9, 6))
    draw_transform(fig, fig.add_gridspec(1, 1)[0], scores, density)
    ax_w, ax_legend, ax_scatter, ax_s = fig.axes

    # One bin contains 10 KO and 5 deletion observations; scaled heights are 1 and 0.5.
    heights = sorted(patch.get_height() for patch in ax_w.patches)
    assert heights == [0.5, 1.0]
    assert np.allclose(
        [line.get_ydata() for line in ax_w.lines if line.get_gid() == "density:w:del"][
            0
        ],
        [0.2, 0.1],
    )
    assert np.allclose(
        [line.get_xdata() for line in ax_s.lines if line.get_gid() == "density:s:del"][
            0
        ],
        [0.2, 0.1],
    )
    assert all(collection.get_rasterized() for collection in ax_scatter.collections)
    assert (
        sum(len(collection.get_offsets()) for collection in ax_scatter.collections)
        == 14
    )
    rug_types = {
        line.get_gid().split(":", 1)[1]
        for axis in (ax_w, ax_s)
        for line in axis.lines
        if line.get_gid() and line.get_gid().startswith("control:")
    }
    assert rug_types == {"WT", "Synonymous", "Nonsense"}
    assert [
        legend.get_texts()[0].get_text()
        for legend in ax_legend.get_children()
        if hasattr(legend, "get_texts")
    ]

    assert _control_type("_wt") == "WT"
    assert _control_type("p.=") == "WT"
    assert _control_type("_sy") == "Synonymous"
    assert _control_type("p.(=)") == "Synonymous"
    assert _control_type("p.Arg42Arg") == "Synonymous"
    assert _control_type("p.Arg123Ter") == "Nonsense"
    assert _control_type("p.Arg7Ter") == "Nonsense"
    assert _control_type("p.Ala12*") == "Nonsense"
    assert _control_type("p.Ala12Val") is None
    assert MODE_COLORS["ko"] == "#e41a1c"
    assert CONTROL_COLORS["WT"] == "#33a02c"
    plt.close(fig)


def test_transform_handles_absent_and_nonfinite_diagnostics() -> None:
    fig = plt.figure()
    draw_transform(
        fig,
        fig.add_gridspec(1, 1)[0],
        pd.DataFrame({"s": [np.nan], "w": [np.inf]}),
        pd.DataFrame(),
    )
    assert len(fig.axes) == 4
    assert not fig.axes[2].collections
    plt.close(fig)


def test_posterior_keeps_parameters_and_uses_top_model_estimates() -> None:
    posterior = pd.DataFrame(
        {
            "score_urn": ["target"] * 4,
            "iteration": [1, 2, 1, 2],
            "chain": [1, 1, 2, 2],
            "draw": [1, 2, 1, 2],
            "batch": ["a"] * 4,
            "model": ["ko", "ko", "del", "del"],
            "top_model": [True, True, False, False],
            "theta_noise": [0.01] * 4,
            "frac_neut": ["0.2", "0.4", "0.6", "0.8"],
            "theta_ko": [0.1, 0.2, 0.3, 0.4],
            "lp__": [-2.0, -1.0, -4.0, -3.0],
        }
    )
    fit_summary = pd.DataFrame(
        {
            "variable": ["frac_neut", "frac_neut", "theta_ko"],
            "rhat": [1.1, 2.0, 1.3],
            "top_model": [False, True, True],
        }
    )
    params = pd.DataFrame(
        {
            "batch": ["a", "a"],
            "top_model": [False, True],
            "frac_neut": ["0.25", "0.75"],
            "theta_ko": [0.05, 0.35],
            "lp__": [-3.0, -1.5],
            "theta_noise": [0.01, 0.01],
            "median": [0.2, 0.3],
        }
    )

    fig = plt.figure(figsize=(10, 5))
    draw_posterior(fig, fig.add_gridspec(1, 1)[0], posterior, fit_summary, params)
    facets = {
        axis.mave_variable: axis for axis in fig.axes if hasattr(axis, "mave_variable")
    }

    assert set(facets) == {"frac_neut", "theta_ko", "lp__"}
    assert facets["frac_neut"].mave_rhat == 2.0
    assert facets["theta_ko"].mave_rhat == 1.3
    assert facets["lp__"].mave_rhat is None
    assert len(facets["frac_neut"].patches) == 100
    assert np.isclose(
        sum(patch.get_height() for patch in facets["frac_neut"].patches), 4
    )
    assert np.allclose(
        [
            line.get_xdata()[0]
            for line in facets["frac_neut"].lines
            if line.get_gid() == "parameter-estimate"
        ],
        [0.75],
    )
    expected_color = matplotlib.colors.to_rgba(
        matplotlib.colors.to_hex(RHAT_CMAP(RHAT_NORM(2.0)))
    )
    assert np.allclose(facets["frac_neut"].patches[0].get_facecolor(), expected_color)
    assert (
        facets["lp__"].patches[0].get_facecolor()[:3]
        == matplotlib.colors.to_rgba(RHAT_MISSING_COLOR)[:3]
    )
    plt.close(fig)


def test_posterior_empty_data_and_loo_order_errors_and_empty_data() -> None:
    empty_fig = plt.figure()
    draw_posterior(
        empty_fig,
        empty_fig.add_gridspec(1, 1)[0],
        pd.DataFrame(),
        pd.DataFrame(),
        pd.DataFrame(),
    )
    assert len(empty_fig.axes) == 1
    plt.close(empty_fig)

    fig, ax = plt.subplots()
    loo = pd.DataFrame(
        {
            "model": ["noise", "neut", "ko", "del", "pos"],
            "elpd_loo": [-50.0, -40.0, -60.0, -45.0, -42.0],
            "se_elpd_loo": [2.0, 1.5, 3.0, 1.0, 1.2],
            "p_loo": [4.0, 3.0, 5.0, 2.0, 2.5],
        }
    )
    draw_loo(ax, loo)
    assert [tick.get_text() for tick in ax.get_yticklabels()] == [
        "ko",
        "del",
        "neut",
        "pos",
        "noise",
    ]
    errorbars = [
        container
        for container in ax.containers
        if isinstance(container, ErrorbarContainer)
    ]
    assert len(errorbars) == 1
    segments = errorbars[0].lines[2][0].get_segments()
    assert np.allclose(segments[0], [[-63.0, 0.0], [-57.0, 0.0]])
    assert np.allclose(segments[1], [[-46.0, 1.0], [-44.0, 1.0]])
    plt.close(fig)

    empty_fig, empty_ax = plt.subplots()
    draw_loo(empty_ax, pd.DataFrame())
    assert "No LOO diagnostics" in [text.get_text() for text in empty_ax.texts]
    plt.close(empty_fig)


def test_posterior_with_no_top_model_keeps_no_fit_summary_or_estimate() -> None:
    posterior = pd.DataFrame({"beta": ["0.2", "0.4"], "model": ["ko", "ko"]})
    fit_summary = pd.DataFrame(
        {"variable": ["beta"], "rhat": [1.1], "top_model": [False]}
    )
    params = pd.DataFrame({"beta": ["0.3"], "top_model": [False]})
    fig = plt.figure()
    draw_posterior(fig, fig.add_gridspec(1, 1)[0], posterior, fit_summary, params)
    facet = next(
        axis for axis in fig.axes if getattr(axis, "mave_variable", None) == "beta"
    )
    assert facet.mave_rhat is None
    assert not [line for line in facet.lines if line.get_gid() == "parameter-estimate"]
    plt.close(fig)
