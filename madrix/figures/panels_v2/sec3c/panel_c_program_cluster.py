#!/usr/bin/env python3
"""Panel C — clustered program heatmap."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import cell_figsize, set_cell_style
from figures.data_loaders import load_v2_predictions
from figures.panels_v2.export_panel import save_panel

STEM = "sec3c_maynard_driver"
LETTER = "C"
SLUG = "program_cluster"


def build(assert_metrics: bool = True):
    pred = load_v2_predictions().copy()
    program_cols = [c for c in pred.columns if c.startswith("program_")]
    sub = pred[pred["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])].copy()
    if sub.empty:
        sub = pred.copy()
    sub["driver_class"] = sub["primary_driver_gene"].astype(str) + " | " + sub["drug_target_class"].astype(str)
    groups = sub.groupby("driver_class", observed=True)[program_cols].median()
    groups = groups.loc[groups.abs().sum(axis=1).sort_values(ascending=False).head(8).index]
    mat = groups.T
    vmax = np.nanmax(np.abs(mat.values))
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=95))
    im = ax.imshow(mat.values, aspect="auto", cmap="coolwarm", vmin=-vmax, vmax=vmax)
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels([x.replace(" | ", "\n") for x in mat.columns], rotation=45, ha="right", fontsize=5)
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels([c.replace("program_", "").replace("_", "/") for c in mat.index], fontsize=6)
    ax.set_title("Predicted program deltas (driver-matched)")
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    fig.subplots_adjust(left=0.18, bottom=0.32, right=0.92, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
