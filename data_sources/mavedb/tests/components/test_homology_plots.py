import matplotlib
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg", force=True)

import matplotlib.pyplot as plt

from data_sources.mavedb.analysis._homology_plots import (
    PLOT_NAMES,
    build_plots,
    save_plots,
)


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


@pytest.fixture
def correlations():
    return pd.DataFrame(
        [
            {
                "study_relationship": "Same Experiment",
                "gene_relationship": "Identical",
                "relationship": "Same Experiment - Identical",
                "percent_identity": 100.0,
                "percent_positions": 100.0,
                "score_urn1": "urn:mavedb:score-1",
                "score_urn2": "urn:mavedb:score-2",
                "shared_variants": 20,
                "pearson": 0.82,
                "pearson_low": 0.55,
                "pearson_high": 0.94,
                "pearson_p": 0.002,
                "pearson_q": 0.008,
                "spearman": 0.75,
                "spearman_p": 0.004,
                "spearman_q": 0.01,
                "cohens_kappa": 0.6,
            },
            {
                "study_relationship": "Different Study",
                "gene_relationship": "Ortholog (one to one)",
                "relationship": "Different Study - Ortholog (one to one)",
                "percent_identity": 80.0,
                "percent_positions": 92.0,
                "score_urn1": "urn:mavedb:score-3",
                "score_urn2": "urn:mavedb:score-4",
                "shared_variants": 60,
                "pearson": 0.55,
                "pearson_low": 0.32,
                "pearson_high": 0.72,
                "pearson_p": 0.02,
                "pearson_q": 0.03,
                "spearman": 0.49,
                "spearman_p": 0.03,
                "spearman_q": 0.04,
                "cohens_kappa": 0.4,
            },
            {
                "study_relationship": "Different Study",
                "gene_relationship": "Paralog (same species)",
                "relationship": "Different Study - Paralog (same species)",
                "percent_identity": 87.5,
                "percent_positions": 76.0,
                "score_urn1": "urn:mavedb:score-5",
                "score_urn2": "urn:mavedb:score-6",
                "shared_variants": 65,
                "pearson": 0.38,
                "pearson_low": 0.12,
                "pearson_high": 0.61,
                "pearson_p": 0.04,
                "pearson_q": 0.05,
                "spearman": 0.32,
                "spearman_p": 0.05,
                "spearman_q": 0.06,
                "cohens_kappa": 0.25,
            },
            {
                "study_relationship": "Different Study",
                "gene_relationship": "Paralog (diff. species)",
                "relationship": "Different Study - Paralog (diff. species)",
                "percent_identity": 92.0,
                "percent_positions": 88.0,
                "score_urn1": "urn:mavedb:score-7",
                "score_urn2": "urn:mavedb:score-8",
                "shared_variants": 60,
                "pearson": -0.18,
                "pearson_low": -0.42,
                "pearson_high": 0.11,
                "pearson_p": 0.2,
                "pearson_q": 0.25,
                "spearman": -0.12,
                "spearman_p": 0.3,
                "spearman_q": 0.32,
                "cohens_kappa": 0.05,
            },
            {
                "study_relationship": "Different Study",
                "gene_relationship": "Paralog (diff. species)",
                "relationship": "Different Study - Paralog (diff. species)",
                "percent_identity": 95.0,
                "percent_positions": 88.0,
                "score_urn1": "urn:mavedb:score-9",
                "score_urn2": "urn:mavedb:score-10",
                "shared_variants": 50,
                "pearson": 0.12,
                "pearson_low": -0.16,
                "pearson_high": 0.38,
                "pearson_p": 0.6,
                "pearson_q": 0.65,
                "spearman": 0.1,
                "spearman_p": 0.7,
                "spearman_q": 0.72,
                "cohens_kappa": 0.02,
            },
        ]
    )


@pytest.fixture
def clinvar_roc():
    rows = []
    for score_type in ("w", "aw", "p", "ap"):
        for homolog_urn in ("study-1", "All"):
            for fpr, tpr, precision in (
                (0.0, 0.0, np.nan),
                (0.2, 0.5, 0.75),
                (1.0, 1.0, 0.5),
            ):
                rows.append(
                    {
                        "score_type": score_type,
                        "type": "All",
                        "same_wt": "Both",
                        "homolog_urn": homolog_urn,
                        "fpr": fpr,
                        "tpr": tpr,
                        "precision": precision,
                        "auc": 0.82 if homolog_urn == "All" else 0.78,
                        "pr_auc": 0.69 if homolog_urn == "All" else 0.64,
                    }
                )
    rows.extend(
        [
            {
                "score_type": "p",
                "type": "Ortholog (one to one)",
                "same_wt": "Same WT",
                "homolog_urn": "All",
                "fpr": 0.0,
                "tpr": 0.0,
                "precision": np.nan,
                "auc": 0.75,
                "pr_auc": 0.6,
            },
            {
                "score_type": "p",
                "type": "Ortholog (one to one)",
                "same_wt": "Same WT",
                "homolog_urn": "All",
                "fpr": 1.0,
                "tpr": 1.0,
                "precision": 0.5,
                "auc": 0.75,
                "pr_auc": 0.6,
            },
        ]
    )
    return pd.DataFrame(rows)


def test_build_plots_returns_all_nine_named_figures(correlations, clinvar_roc):
    plots = build_plots(correlations, clinvar_roc)

    assert tuple(plots) == PLOT_NAMES
    assert len(plots) == 9
    assert all(figure.axes for figure in plots.values())
    assert plots["spearman_distribution"].axes[0].get_xlabel() == "Spearman Correlation"


def test_pr_panel_uses_recall_and_precision_without_a_reference_diagonal(
    correlations, clinvar_roc
):
    figure = build_plots(correlations, clinvar_roc)["clinvar_roc_curves"]
    pr_line = next(
        line
        for axis in figure.axes
        for line in axis.lines
        if line.get_gid() == "clinvar-pr:p:All:Both:All"
    )
    pr_axis = pr_line.axes

    np.testing.assert_allclose(pr_line.get_xdata(), [0.5, 1.0])
    np.testing.assert_allclose(pr_line.get_ydata(), [0.75, 0.5])
    assert pr_axis.get_xlabel() == "Recall (TPR)"
    assert all(line.get_gid() != "clinvar-roc-reference" for line in pr_axis.lines)


def test_filtered_identity_plot_applies_identity_and_shared_variant_filters(
    correlations, clinvar_roc
):
    figure = build_plots(correlations, clinvar_roc)[
        "correlation_vs_percent_identity_filtered"
    ]
    points = [
        collection
        for axis in figure.axes
        for collection in axis.collections
        if collection.get_gid() == "points:correlation_vs_percent_identity_filtered"
    ]
    offsets = np.concatenate([collection.get_offsets() for collection in points])

    assert sorted(offsets[:, 0].tolist()) == [80.0, 92.0]


def test_identity_boxplot_uses_r_cut_width_right_closed_boundaries():
    # R cut_width(center=2.5) puts 5 and 75 in the lower, right-closed bin.
    frame = pd.DataFrame(
        {
            "percent_identity": [4.9, 5.0, 74.9, 75.0],
            "pearson": [0.1, 0.2, 0.3, 0.4],
            "pearson_q": [0.02, 0.02, 0.02, 0.02],
        }
    )
    figure = build_plots(frame, pd.DataFrame())[
        "correlation_vs_percent_identity_boxplot"
    ]
    box_ids = {
        artist.get_gid()
        for artist in figure.axes[0].patches
        if artist.get_gid() is not None
    }

    assert "identity-box:0–5:q > 0.01" in box_ids
    assert "identity-box:70–75:q > 0.01" in box_ids


def test_save_plots_writes_each_requested_format(correlations, clinvar_roc, tmp_path):
    plots = build_plots(correlations, clinvar_roc)

    paths = save_plots(plots, tmp_path / "figures", formats=("png", "pdf"), dpi=50)

    assert len(paths) == len(PLOT_NAMES) * 2
    assert {path.suffix for path in paths} == {".png", ".pdf"}
    assert all(path.is_file() and path.stat().st_size > 0 for path in paths)


def test_empty_and_sparse_tables_still_build_all_figures():
    empty = pd.DataFrame()
    plots = build_plots(empty, empty)
    assert tuple(plots) == PLOT_NAMES
    for figure in plots.values():
        figure.canvas.draw()

    sparse_correlations = pd.DataFrame(
        [
            {
                "gene_relationship": "Identical",
                "relationship": "Same Experiment - Identical",
                "shared_variants": 1,
                "pearson": 1.0,
                "spearman": 1.0,
                "percent_identity": 100.0,
                "pearson_q": np.nan,
            }
        ]
    )
    sparse_clinvar = pd.DataFrame(
        [
            {
                "score_type": "p",
                "type": "All",
                "same_wt": "Both",
                "homolog_urn": "All",
                "fpr": 0.0,
                "tpr": 1.0,
                "precision": 1.0,
                "auc": 1.0,
                "pr_auc": 1.0,
            }
        ]
    )
    sparse_plots = build_plots(sparse_correlations, sparse_clinvar)
    for figure in sparse_plots.values():
        figure.canvas.draw()


def test_save_plots_rejects_nonpositive_dpi(tmp_path):
    with pytest.raises(ValueError, match="dpi"):
        save_plots({}, tmp_path, dpi=0)
