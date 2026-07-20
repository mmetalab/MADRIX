#!/usr/bin/env python3
"""Panel A — compartment-split UMAP."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.panels_v2.export_panel import save_panel
from figures.panels_v2.sec3a.maynard_shared import category_colors, load_cohort_context

STEM = "sec3a_maynard_cohort"
LETTER = "A"
SLUG = "compartment_umap"


def build(assert_metrics: bool = True):
    ctx = load_cohort_context()
    obs = ctx["obs"]
    mal = obs["cell_type_clean"].astype(str) == "Malignant"
    set_cell_style()
    fig, axes = plt.subplots(1, 2, figsize=cell_figsize("full", height_mm=72), sharex=True, sharey=True)
    for ax, mask, title, color in zip(
        axes,
        [~mal, mal],
        ["Non-malignant", "Malignant"],
        [OKABE_ITO["sky_blue"], OKABE_ITO["vermillion"]],
    ):
        sub = obs[mask]
        ax.scatter(sub["umap1_num"], sub["umap2_num"], s=1.5 if mask.sum() > mal.sum() else 2.5,
                   c=color, alpha=0.5, linewidth=0, rasterized=True)
        ax.set_title(f"{title} (n={len(sub):,})")
        ax.set_xticks([])
        ax.set_yticks([])
    axes[0].set_ylabel("UMAP2")
    axes[0].set_xlabel("UMAP1")
    fig.suptitle("Maynard tumor microenvironment", fontsize=7, y=1.02)
    fig.subplots_adjust(wspace=0.08, left=0.08, right=0.98, top=0.88, bottom=0.12)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
