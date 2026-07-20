#!/usr/bin/env python3
"""Panel D — win fraction by effect tertile."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_tahoe_cv, paired_tahoe_cv_drug_only
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec2_tahoe_genotype"
LETTER = "D"
SLUG = "tertile_win"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("tahoe_mutation_win_percent", snap["tahoe_mutation_win_percent"])
    cv = load_tahoe_cv()
    paired = paired_tahoe_cv_drug_only(cv)
    effect = cv.pivot_table(index=["target_line", "drug"], values="true_lfc_mean_abs", aggfunc="median")
    merged = paired.set_index(["target_line", "drug"]).join(effect).reset_index().dropna(subset=["true_lfc_mean_abs"])
    merged["effect_bin"] = pd.qcut(merged["true_lfc_mean_abs"], q=min(3, merged["true_lfc_mean_abs"].nunique()), labels=False, duplicates="drop")
    merged["win"] = merged["delta"] > 0
    stats = merged.groupby("effect_bin", observed=True).agg(win_frac=("win", "mean"), n=("win", "size"))
    labels = ["Low", "Mid", "High"][: len(stats)]
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=72))
    x = np.arange(len(stats))
    ax.bar(x, stats["win_frac"], color=OKABE_ITO["green"], width=0.6)
    for xi, (_, row) in enumerate(stats.iterrows()):
        ax.text(xi, row["win_frac"] + 0.03, f"n={int(row['n'])}", ha="center", fontsize=6)
    ax.axhline(0.5, color="#777777", lw=0.7, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Mutation win fraction")
    ax.set_xlabel("True effect-size tertile")
    ax.set_title("Paired condition wins")
    annotate_headline(ax, f"overall win = {snap['tahoe_mutation_win_percent']:.1f}%")
    fig.subplots_adjust(left=0.16, bottom=0.14, right=0.98, top=0.88)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
