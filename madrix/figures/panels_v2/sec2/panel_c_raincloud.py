#!/usr/bin/env python3
"""Panel C — condition-level raincloud."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, paired_tahoe_cv_drug_only
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel
from figures.panels_v2.viz_utils import half_violin

STEM = "sec2_tahoe_genotype"
LETTER = "C"
SLUG = "raincloud"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("tahoe_median_delta_r2_logfc", snap["tahoe_median_delta_r2_logfc"])
    paired = paired_tahoe_cv_drug_only()
    order = paired.groupby("target_line", observed=True)["delta"].median().sort_values().index.tolist()
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=95))
    rng = np.random.default_rng(0)
    for yi, line in enumerate(order):
        vals = paired.loc[paired["target_line"] == line, "delta"].to_numpy()
        half_violin(ax, vals, pos=yi - 0.22, width=0.18, color=OKABE_ITO["sky_blue"])
        jitter = rng.uniform(-0.08, 0.08, size=len(vals))
        ax.scatter(vals, yi + jitter, s=6, color="#888888", alpha=0.4, linewidth=0, rasterized=True)
        ax.scatter(np.median(vals), yi, marker="D", s=22, color=OKABE_ITO["orange"], zorder=3)
    ax.axvline(0, color="black", lw=0.7)
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels(order, fontsize=6)
    ax.set_xlabel("Δ R² logFC (mutation − free)")
    ax.set_title("Condition-level mutation benefit")
    annotate_headline(ax, f"median Δ = {snap['tahoe_median_delta_r2_logfc']:+.4f}")
    fig.subplots_adjust(left=0.18, bottom=0.1, right=0.98, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
