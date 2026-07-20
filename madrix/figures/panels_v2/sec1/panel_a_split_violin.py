#!/usr/bin/env python3
"""Panel A — split violin + box for sci-Plex OOD performance."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_metrics_top20
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec1_sciplex_chemistry"
LETTER = "A"
SLUG = "split_violin"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("sci_plex_ood_logfc_median", snap["sci_plex_ood_logfc_median"])
    df = load_metrics_top20()
    order = ["train", "valid", "ood"]
    colors = [OKABE_ITO["blue"], OKABE_ITO["sky_blue"], OKABE_ITO["orange"]]
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=78))
    data = [df.loc[df["split"] == s, "r2_mean_lfc_deg"].dropna().values for s in order]
    parts = ax.violinplot(data, positions=np.arange(3), widths=0.7, showmeans=False, showextrema=False)
    for body, color in zip(parts["bodies"], colors):
        body.set_facecolor(color)
        body.set_edgecolor("#555555")
        body.set_alpha(0.55)
    bp = ax.boxplot(data, positions=np.arange(3), widths=0.22, patch_artist=True, showfliers=False)
    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor("white")
        patch.set_edgecolor(color)
    for i, vals in enumerate(data):
        jitter = np.random.default_rng(0).uniform(-0.08, 0.08, size=len(vals))
        ax.scatter(i + jitter, vals, s=4, color=colors[i], alpha=0.25, linewidth=0, rasterized=True)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_xticks(np.arange(3))
    ax.set_xticklabels(["Train", "Valid", "OOD"])
    ax.set_ylabel("R² logFC (top-20 DEG)")
    ax.set_title("sci-Plex split performance")
    annotate_headline(ax, f"OOD median = {snap['sci_plex_ood_logfc_median']:.4f}")
    fig.subplots_adjust(left=0.18, bottom=0.16, right=0.98, top=0.88)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
