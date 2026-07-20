#!/usr/bin/env python3
"""Panel B — few-shot slopegraph."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import load_tahoe_cv, paired_tahoe_cv_drug_only
from figures.panels_v2.export_panel import save_panel

STEM = "sec2_tahoe_genotype"
LETTER = "B"
SLUG = "slopegraph"
HIGHLIGHT = {"A549", "SHP-77"}


def build(assert_metrics: bool = True):
    cv = load_tahoe_cv()
    paired = paired_tahoe_cv_drug_only(cv)
    med = paired.groupby("target_line", observed=True)["delta"].median().sort_values()
    pivot = cv.pivot_table(index="target_line", columns="model", values="r2_lfc", aggfunc="median")
    order = med.index.tolist()
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=110))
    y = np.arange(len(order))
    for yi, line in enumerate(order):
        free = float(pivot.loc[line, "free"])
        mut = float(pivot.loc[line, "mutation"])
        lw = 1.4 if line in HIGHLIGHT else 0.8
        color = OKABE_ITO["orange"] if line in HIGHLIGHT else "#666666"
        ax.plot([free, mut], [yi, yi], color=color, lw=lw, zorder=2)
        ax.scatter(free, yi, s=20, color=OKABE_ITO["blue"], zorder=3)
        ax.scatter(mut, yi, s=24, color=OKABE_ITO["orange"], zorder=4)
    ax.axvline(0, color="#999999", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=6)
    ax.set_xlabel("Median R² logFC")
    ax.set_title("Few-shot: free → mutation")
    ax.scatter([], [], s=14, color=OKABE_ITO["blue"], label="Free")
    ax.scatter([], [], s=16, color=OKABE_ITO["orange"], label="Mutation")
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    fig.subplots_adjust(left=0.22, bottom=0.1, right=0.98, top=0.92)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
