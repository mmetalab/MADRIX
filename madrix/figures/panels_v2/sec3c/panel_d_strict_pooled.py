#!/usr/bin/env python3
"""Panel D — strict vs pooled pred-obs alignment."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_v2_validation
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec3c_maynard_driver"
LETTER = "D"
SLUG = "strict_pooled"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("pooled_training_pearson_deltaX", snap["pooled_training_pearson_deltaX"])
    eval_df = load_v2_validation()
    scopes = ["pooled_driver_state_class", "strict_patient_state_drug"]
    set_cell_style()
    fig, axes = plt.subplots(1, 2, figsize=cell_figsize("one_col", height_mm=78), sharex=True, sharey=True)
    titles = {"pooled_driver_state_class": "Pooled", "strict_patient_state_drug": "Strict"}
    for ax, scope in zip(axes, scopes):
        sub = eval_df[eval_df["validation_scope"] == scope]
        x = sub["pred_delta_l2"].to_numpy(dtype=float)
        y = sub["observed_delta_l2"].to_numpy(dtype=float)
        ok = np.isfinite(x) & np.isfinite(y)
        ax.scatter(x[ok], y[ok], s=12, color=OKABE_ITO["blue"], alpha=0.6, linewidth=0)
        lims = [0, max(x[ok].max() if ok.any() else 1, y[ok].max() if ok.any() else 1) * 1.05]
        ax.plot(lims, lims, "--", color="#888888", lw=0.6)
        ax.set_xlim(lims)
        ax.set_ylim(lims)
        ax.set_title(titles[scope])
        ax.set_xlabel("Predicted Δ L2")
    axes[0].set_ylabel("Observed Δ L2")
    annotate_headline(axes[1], f"pooled ref = {snap['pooled_training_pearson_deltaX']:.4f}")
    fig.subplots_adjust(wspace=0.35, left=0.14, bottom=0.14, right=0.98, top=0.88)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
