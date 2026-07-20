#!/usr/bin/env python3
"""Panel B — malignant patient UMAP with centroids."""

from __future__ import annotations

import matplotlib.pyplot as plt

from cell_figure_style import cell_figsize, set_cell_style
from figures.panels_v2.export_panel import save_panel
from figures.panels_v2.sec3a.maynard_shared import category_colors, load_cohort_context, ordered_counts

STEM = "sec3a_maynard_cohort"
LETTER = "B"
SLUG = "patient_umap"


def build(assert_metrics: bool = True):
    ctx = load_cohort_context()
    obs = ctx["obs"]
    patient_col = ctx["patient_col"]
    mal = obs[obs["cell_type_clean"].astype(str) == "Malignant"].copy()
    order = list(ordered_counts(mal[patient_col]))
    colors = category_colors(order)
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=78))
    for pat in order:
        sub = mal[mal[patient_col].astype(str) == pat]
        ax.scatter(sub["umap1_num"], sub["umap2_num"], s=3, c=colors[pat], label=f"{pat} (n={len(sub)})",
                   linewidth=0, alpha=0.75, rasterized=True)
        ax.scatter(sub["umap1_num"].median(), sub["umap2_num"].median(), s=50, c=colors[pat],
                   edgecolors="black", linewidths=0.6, zorder=4)
        ax.annotate(pat, (sub["umap1_num"].median(), sub["umap2_num"].median()), fontsize=5,
                    ha="center", va="bottom", xytext=(0, 3), textcoords="offset points")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title("Malignant cells by patient")
    ax.legend(frameon=False, fontsize=5, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.subplots_adjust(left=0.12, bottom=0.12, right=0.78, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
