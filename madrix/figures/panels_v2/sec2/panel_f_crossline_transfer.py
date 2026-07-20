#!/usr/bin/env python3
"""Panel F — cross-line transfer logFC heatmap excerpt (Tahoe)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import cell_figsize, set_cell_style
from figures.data_loaders import RESULTS, compute_snapshot_metrics
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec2_tahoe_genotype"
LETTER = "F"
SLUG = "crossline_transfer"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("transfer_offdiag_logfc_median", snap["transfer_offdiag_logfc_median"], tol=0.05)
    tm = pd.read_csv(RESULTS / "transfer_matrix.csv")
    mat = tm.pivot(index="src", columns="tgt", values="r2_lfc")
    order = sorted(set(mat.index) & set(mat.columns))
    mat = mat.loc[order, order]
    offdiag = mat.values[~np.eye(len(order), dtype=bool)]
    offdiag_med = float(np.nanmedian(offdiag))
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=95))
    masked = mat.copy()
    np.fill_diagonal(masked.values, np.nan)
    im = ax.imshow(masked.values, cmap="RdBu_r", vmin=-6, vmax=1, aspect="auto")
    ax.set_xticks(range(len(order)))
    ax.set_yticks(range(len(order)))
    ax.set_xticklabels(order, rotation=90, fontsize=5)
    ax.set_yticklabels(order, fontsize=5)
    ax.set_xlabel("Target line")
    ax.set_ylabel("Source line")
    ax.set_title("Cross-line transfer R² logFC")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    annotate_headline(ax, f"Off-diagonal median = {offdiag_med:.2f}")
    fig.subplots_adjust(left=0.22, bottom=0.28, right=0.88, top=0.90)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
