#!/usr/bin/env python3
"""Panel C — malignant state UMAP with hulls."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon
from scipy.spatial import ConvexHull

from cell_figure_style import cell_figsize, set_cell_style
from figures.panels_v2.export_panel import save_panel
from figures.panels_v2.sec3a.maynard_shared import category_colors, load_cohort_context, major_categories, ordered_counts

STEM = "sec3a_maynard_cohort"
LETTER = "C"
SLUG = "state_umap"


def build(assert_metrics: bool = True):
    ctx = load_cohort_context()
    obs = ctx["obs"]
    mal = obs[obs["cell_type_clean"].astype(str) == "Malignant"].copy()
    mal["state_plot"] = major_categories(mal["cell_state_clean"], 10, 8, keep_unknown=False)
    order = list(ordered_counts(mal["state_plot"]))
    colors = category_colors(order)
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=78))
    for st in order:
        sub = mal[mal["state_plot"].astype(str) == st]
        pts = sub[["umap1_num", "umap2_num"]].to_numpy()
        ax.scatter(pts[:, 0], pts[:, 1], s=3, c=colors[st], label=st, linewidth=0, alpha=0.7, rasterized=True)
        if len(pts) >= 8:
            try:
                hull = ConvexHull(pts)
                poly = Polygon(pts[hull.vertices], fill=False, edgecolor=colors[st], linewidth=0.6, alpha=0.5)
                ax.add_patch(poly)
            except Exception:
                pass
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title("Malignant transcriptional states")
    ax.legend(frameon=False, fontsize=5, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.subplots_adjust(left=0.12, bottom=0.12, right=0.72, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
