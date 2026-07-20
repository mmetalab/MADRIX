#!/usr/bin/env python3
"""Panel D — OOD effect bubble screen."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_metrics_top20, load_ood_screen
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec1_sciplex_chemistry"
LETTER = "D"
SLUG = "bubble_screen"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("ood_effect_magnitude_pearson_r", snap["ood_effect_magnitude_pearson_r"])
    screen = load_ood_screen()
    metrics = load_metrics_top20()
    ood = metrics[(metrics["split"] == "ood") & (metrics["dose"] == 10000.0)]
    r2 = ood.groupby("drug", as_index=False)["r2_mean_lfc_deg"].median()
    merged = screen.merge(r2, left_on="drug", right_on="drug", how="left")
    r = float(snap["ood_effect_magnitude_pearson_r"])
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=78))
    sizes = np.clip(merged["r2_mean_lfc_deg"].fillna(0.1).to_numpy() * 120, 20, 200)
    ax.scatter(merged["true_mag"], merged["pred_mag"], s=sizes, color=OKABE_ITO["blue"], alpha=0.75, linewidth=0.3, edgecolors="#333333")
    for _, row in merged.iterrows():
        ax.annotate(row.get("short", str(row["drug"])[:10]), (row["true_mag"], row["pred_mag"]), fontsize=5, xytext=(2, 2), textcoords="offset points")
    lim = [0, max(merged["true_mag"].max(), merged["pred_mag"].max()) * 1.08]
    ax.plot(lim, lim, "--", color="#888888", lw=0.7)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("True mean |logFC|")
    ax.set_ylabel("Predicted mean |logFC|")
    ax.set_title(f"OOD effect screen (r = {r:.4f})")
    annotate_headline(ax, f"r = {r:.4f} · n = {len(merged)} drugs")
    fig.subplots_adjust(left=0.16, bottom=0.14, right=0.98, top=0.88)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
