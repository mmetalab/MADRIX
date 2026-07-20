#!/usr/bin/env python3
"""Panel B — MoA-ranked drug accuracy dot plot."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import load_metrics_top20
from figures.panels_v2.export_panel import save_panel
from figures.panels_v2.moa import MOA_COLORS, assign_moa

STEM = "sec1_sciplex_chemistry"
LETTER = "B"
SLUG = "moa_rank"


def build(assert_metrics: bool = True):
    df = load_metrics_top20()
    sub = df[(df["dose"] == 10000.0)].copy()
    sub["moa"] = sub["drug"].map(assign_moa)
    agg = sub.groupby(["drug", "split", "moa"], as_index=False)["r2_mean_deg"].median()
    agg = agg.sort_values("r2_mean_deg")
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=95))
    y = np.arange(len(agg))
    colors = [MOA_COLORS.get(m, MOA_COLORS["Other"]) for m in agg["moa"]]
    ax.scatter(agg["r2_mean_deg"], y, s=18, c=colors, linewidths=0, alpha=0.85)
    for yi, (_, row) in enumerate(agg.iterrows()):
        if row["split"] == "ood":
            ax.scatter(row["r2_mean_deg"], yi, s=40, facecolors="none", edgecolors="black", linewidths=0.9, zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels([d[:24] for d in agg["drug"]], fontsize=5)
    ax.set_xlabel("Median R² mean (top-20, 10 µM)")
    ax.set_title("Drug accuracy ranked by MoA")
    handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=6, label=k)
               for k, c in MOA_COLORS.items() if k in agg["moa"].values]
    ax.legend(handles=handles, frameon=False, loc="lower right", fontsize=5, ncol=2)
    fig.subplots_adjust(left=0.28, bottom=0.12, right=0.98, top=0.92)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
