#!/usr/bin/env python3
"""Panel A — per-line OOD dot-strip."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_perline
from figures.metrics_contract import assert_approx, assert_int
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec2_tahoe_genotype"
LETTER = "A"
SLUG = "dot_strip"
HIGHLIGHT = {"A549", "SHP-77"}


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_int("perline_positive_lines", int(snap["perline_positive_lines"]), expected=10)
        assert_approx("a549_perline_median", snap["a549_perline_median"], expected=0.674, tol=0.01)
    pl = load_perline()
    med = pl.groupby("line", observed=True)["r2_lfc"].median().sort_values()
    n_pos = int((med > 0).sum())
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=110))
    y = np.arange(len(med))
    rng = np.random.default_rng(1)
    for yi, line in enumerate(med.index):
        vals = pl.loc[pl["line"] == line, "r2_lfc"].dropna().to_numpy()
        jitter = rng.uniform(-0.12, 0.12, size=len(vals))
        color = OKABE_ITO["green"] if med.loc[line] > 0 else OKABE_ITO["vermillion"]
        ax.scatter(vals, yi + jitter, s=6 + 0.4 * len(vals), color=color, alpha=0.45, linewidth=0, rasterized=True)
        ax.scatter(med.loc[line], yi, marker="D", s=28, color=color, edgecolors="black", linewidths=0.6, zorder=4)
        if line in HIGHLIGHT:
            ax.scatter(med.loc[line], yi, s=80, facecolors="none", edgecolors="black", linewidths=1.2, zorder=5)
    ax.axvline(0, color="#888888", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(med.index, fontsize=6)
    ax.set_xlabel("R² logFC (held-out drugs)")
    ax.set_title(f"Per-line OOD models ({n_pos}/{len(med)} positive)")
    annotate_headline(ax, f"{n_pos}/{len(med)} positive · A549 = {snap['a549_perline_median']:.3f}")
    fig.subplots_adjust(left=0.22, bottom=0.08, right=0.98, top=0.94)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
