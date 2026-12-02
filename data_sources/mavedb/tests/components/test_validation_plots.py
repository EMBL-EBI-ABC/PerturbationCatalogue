from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from data_sources.mavedb.analysis._validation_plots import (
    PLOT_NAMES,
    build_plots,
    save_plots,
)


def _tables() -> dict[str, pd.DataFrame]:
    scores = pd.DataFrame(
        {
            "s": [-100.0, -1.0, 0.0, 1.0, 10.0, 1000.0],
            "w": [0.1, 0.5, 0.9, 1.0, 1.2, 1.8],
            "mode_density": ["ko", "del", "neut", "neut", "pos", "noise"],
        }
    )
    controls = pd.DataFrame(
        {
            "w": [0.9, 1.0, 0.2],
            "wt_mut": [True, False, False],
            "synonymous_mut": [False, True, False],
            "nonsense_mut": [False, False, True],
            "cat": [False, False, True],
        }
    )
    clinvar = pd.DataFrame(
        {
            "w": [0.2, 1.0, 1.8],
            "clnsig": ["pathogenic", "uncertain significance", "benign"],
        }
    )
    gwas = pd.DataFrame({"w": [0.2, 1.0, 1.8], "gwas_hit": [True, False, True]})
    roc_frames = {}
    summary_rows = []
    for benchmark, score_types, table_name in (
        ("controls", ("s", "ns", "w", "p"), "ctrl_roc"),
        ("clinvar", ("s", "ns", "w", "aw", "p", "ap"), "clinvar_roc"),
        ("gwas", ("s", "ns", "w", "aw", "p", "ap"), "gwas_roc"),
    ):
        rows = []
        for score_type in score_types:
            for score_urn, fpr, tpr, precision in (
                ("study-1", [0.0, 0.2, 1.0], [0.0, 0.5, 1.0], [1.0, 0.75, 0.5]),
                ("all", [0.0, 0.3, 1.0], [0.0, 0.6, 1.0], [1.0, 0.8, 0.5]),
            ):
                for x_value, y_value, precision_value in zip(fpr, tpr, precision):
                    rows.append(
                        {
                            "score_type": score_type,
                            "score_urn": score_urn,
                            "fpr": x_value,
                            "tpr": y_value,
                            "precision": precision_value,
                            "auc": 0.8,
                            "pr_auc": 0.7,
                        }
                    )
                summary_rows.append(
                    {
                        "benchmark": benchmark,
                        "score_type": score_type,
                        "score_urn": score_urn,
                        "auc": 0.8,
                        "pr_auc": 0.7,
                    }
                )
        roc_frames[table_name] = pd.DataFrame(rows)
    return {
        "scores": scores,
        "controls": controls,
        "clinvar_matches": clinvar,
        "gwas_matches": gwas,
        **roc_frames,
        "auc_summary": pd.DataFrame(summary_rows),
    }


def test_build_plots_returns_the_ten_named_figures() -> None:
    plots = build_plots(_tables())
    try:
        assert tuple(plots) == PLOT_NAMES
        assert all(isinstance(figure, Figure) for figure in plots.values())
        control_colors = {
            line.get_label(): line.get_color()
            for line in plots["control_distribution"].axes[0].lines
        }
        assert control_colors["WT"] == "#33a02c"
        assert control_colors["Synonymous"] == "#b2df8a"
        assert control_colors["Nonsense"] == "#e41a1c"
    finally:
        for figure in plots.values():
            plt.close(figure)


def test_empty_and_singular_inputs_build_informative_figures() -> None:
    empty_plots = build_plots({})
    singular_tables = {
        "scores": pd.DataFrame({"s": [3.0], "w": [1.0], "mode_density": ["neut"]}),
        "controls": pd.DataFrame({"w": [1.0], "wt_mut": [True], "cat": [False]}),
        "clinvar_matches": pd.DataFrame({"w": [1.0], "clnsig": ["pathogenic"]}),
        "gwas_matches": pd.DataFrame({"w": [1.0], "gwas_hit": [False]}),
    }
    singular_plots = build_plots(singular_tables)
    try:
        assert tuple(empty_plots) == PLOT_NAMES
        assert tuple(singular_plots) == PLOT_NAMES
        assert any(
            "singular sample shown as rug" in text.get_text()
            for text in singular_plots["control_distribution"].axes[0].texts
        )
        assert any(
            "No GWAS hits" in text.get_text()
            for text in singular_plots["gwas_distribution"].axes[0].texts
        )
    finally:
        for figure in (*empty_plots.values(), *singular_plots.values()):
            plt.close(figure)


def test_precision_recall_uses_tpr_as_recall_x_axis() -> None:
    plots = build_plots(_tables())
    try:
        pr_ax = plots["control_roc_curves"].axes[5]
        assert pr_ax.get_xlabel().startswith("Recall")
        pooled_lines = [
            line
            for line in pr_ax.lines
            if line.get_color() == "black" and len(line.get_xdata()) == 3
        ]
        assert len(pooled_lines) == 1
        np.testing.assert_allclose(pooled_lines[0].get_xdata(), [0.0, 0.6, 1.0])
        np.testing.assert_allclose(pooled_lines[0].get_ydata(), [1.0, 0.8, 0.5])
    finally:
        for figure in plots.values():
            plt.close(figure)


def test_save_plots_writes_png_and_pdf(tmp_path: Path) -> None:
    plots = build_plots(_tables())
    try:
        paths = save_plots(
            {"distributions": plots["distributions"]},
            tmp_path,
            formats=("png", "pdf"),
            dpi=60,
        )
        assert [path.suffix for path in paths] == [".png", ".pdf"]
        assert all(path.is_file() and path.stat().st_size > 0 for path in paths)
    finally:
        for figure in plots.values():
            plt.close(figure)
