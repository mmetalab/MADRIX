#!/usr/bin/env python3
"""Panel A — LOPO forest plot."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_lopo_summary
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec3b_maynard_lopo"
LETTER = "A"
SLUG = "forest_lopo"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("lopo_pooled_pearson_deltaX", snap["lopo_pooled_pearson_deltaX"])
        assert_approx("pooled_training_pearson_deltaX", snap["pooled_training_pearson_deltaX"])
    summary = load_lopo_summary().sort_values("holdout_patient")
    pooled_ref = snap["pooled_training_pearson_deltaX"]
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=78))
    y = np.arange(len(summary))
    vals = summary["pooled_driver_state_class_median_pearson"].fillna(0)
    ax.hlines(y, 0, vals, color="#CCCCCC", lw=0.8)
    ax.scatter(vals, y, s=40, color=OKABE_ITO["blue"], zorder=3)
    strict = summary["strict_patient_state_drug_median_pearson"]
    mask = strict.notna()
    if mask.any():
        ax.scatter(strict[mask], y[mask], s=28, color=OKABE_ITO["vermillion"], marker="s", zorder=4, label="Strict")
    ax.axvline(pooled_ref, color=OKABE_ITO["orange"], lw=1.0, ls="--", label=f"Pooled ref ({pooled_ref:.3f})")
    ax.axvline(0, color="#999999", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(summary["holdout_patient"])
    ax.set_xlabel("Median Pearson ΔX")
    ax.set_title("Leave-one-patient-out validation")
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    annotate_headline(ax, f"LOPO pooled = {snap['lopo_pooled_pearson_deltaX']:.4f}")
    fig.subplots_adjust(left=0.18, bottom=0.12, right=0.98, top=0.88)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
