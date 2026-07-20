#!/usr/bin/env python3
"""Panel E — mean-expression R² by split (sci-Plex)."""

from __future__ import annotations

import matplotlib.pyplot as plt

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import load_metrics_top20
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec1_sciplex_chemistry"
LETTER = "E"
SLUG = "mean_expression_split"


def build(assert_metrics: bool = False):
    df = load_metrics_top20()
    order = ["train", "valid", "ood"]
    colors = [OKABE_ITO["blue"], OKABE_ITO["sky_blue"], OKABE_ITO["orange"]]
    medians = {s: float(df.loc[df["split"] == s, "r2_mean_deg"].median()) for s in order}
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=78))
    data = [df.loc[df["split"] == s, "r2_mean_deg"].dropna().values for s in order]
    bp = ax.boxplot(data, positions=[0, 1, 2], patch_artist=True, widths=0.55)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["Train", "Valid", "OOD"])
    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)
    ax.set_ylim(0.9, 1.0)
    ax.set_ylabel("R² mean expression (top-20 DEG)")
    ax.set_title("Mean post-treatment expression")
    annotate_headline(ax, f"OOD median = {medians['ood']:.4f}")
    fig.subplots_adjust(left=0.18, bottom=0.16, right=0.98, top=0.88)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
