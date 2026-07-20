#!/usr/bin/env python3
"""Panel E — per-line OOD regime summary (Tahoe)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_perline
from figures.metrics_contract import assert_int
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec2_tahoe_genotype"
LETTER = "E"
SLUG = "perline_summary"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_int("perline_positive_lines", int(snap["perline_positive_lines"]), expected=10)
    pl = load_perline()
    med = pl.groupby("line", observed=True)["r2_lfc"].median().sort_values()
    n_pos = int((med > 0).sum())
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=110))
    y = np.arange(len(med))
    colors = [OKABE_ITO["green"] if v > 0 else OKABE_ITO["vermillion"] for v in med.values]
    ax.barh(y, med.values, color=colors, height=0.72, alpha=0.85)
    ax.axvline(0, color="#888888", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(med.index, fontsize=6)
    ax.set_xlabel("Median R² logFC (held-out drugs per line)")
    ax.set_title("Per-line held-out-drug models")
    annotate_headline(ax, f"{n_pos}/{len(med)} positive · A549 = {snap['a549_perline_median']:.3f}")
    fig.subplots_adjust(left=0.24, bottom=0.08, right=0.98, top=0.94)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
