#!/usr/bin/env python3
"""Panel C — HDAC train vs OOD dumbbell."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_metrics_top20
from figures.metrics_contract import assert_approx
from figures.panels.common import bar_value_labels
from figures.panels_v2.export_panel import save_panel
from sciplex_plot_utils import drug_r2_median

STEM = "sec1_sciplex_chemistry"
LETTER = "C"
SLUG = "hdac_dumbbell"

HDAC = [
    ("Pracinostat (SB939)", "Pracinostat"),
    ("Dacinostat (LAQ824)", "Dacinostat"),
    ("Givinostat (ITF2357)", "Givinostat"),
]


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("givinostat_10uM_ood_logfc_r2", snap["givinostat_10uM_ood_logfc_r2"])
        assert_approx("pracinostat_10uM_ood_logfc_r2", snap["pracinostat_10uM_ood_logfc_r2"])
        assert_approx("dacinostat_10uM_ood_logfc_r2", snap["dacinostat_10uM_ood_logfc_r2"])
    df = load_metrics_top20()
    labels, train_vals, ood_vals = [], [], []
    for drug, short in HDAC:
        labels.append(short)
        train_vals.append(drug_r2_median(df, drug, split="train") or np.nan)
        ood_vals.append(drug_r2_median(df, drug, split="ood") or np.nan)
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=72))
    y = np.arange(len(labels))
    for yi, t, o in zip(y, train_vals, ood_vals):
        ax.plot([t, o], [yi, yi], color="#777777", lw=1.0, zorder=1)
        ax.scatter(t, yi, s=36, color=OKABE_ITO["blue"], zorder=2, label="Train" if yi == 0 else None)
        ax.scatter(o, yi, s=40, color=OKABE_ITO["orange"], zorder=3, label="OOD" if yi == 0 else None)
    ax.axvline(0, color="#888888", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("R² logFC (10 µM)")
    ax.set_title("OOD HDAC exemplars")
    ax.set_xlim(min(-0.1, min(train_vals + ood_vals) - 0.05), 1.05)
    ax.legend(frameon=False, loc="lower right", fontsize=6)
    bar_value_labels(ax, ood_vals, y, fmt="{:.3f}")
    fig.subplots_adjust(left=0.22, bottom=0.14, right=0.98, top=0.88)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
