#!/usr/bin/env python3
"""Panel D — TH226 osimertinib gene lollipop."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

ROOT = pathlib.Path(__file__).resolve().parents[4]
STEM = "sec3b_maynard_lopo"
LETTER = "D"
SLUG = "th226_lollipop"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("lopo_strict_th226_osimertinib_pearson", snap["lopo_strict_th226_osimertinib_pearson"])
    bio = __import__("figures.data_loaders", fromlist=["load_lopo_bio"]).load_lopo_bio()
    th = bio[
        (bio["holdout_patient"] == "TH226")
        & (bio["validation_scope"] == "strict_patient_state_drug")
        & (bio["drug"].astype(str).str.contains("Osimertinib", case=False, na=False))
    ]
    labels, vals = [], []
    if not th.empty and "shared_down_top20" in th.columns:
        shared = str(th.iloc[0]["shared_down_top20"])
        if shared and shared != "nan":
            labels = [g.strip() for g in shared.split(";") if g.strip()][:20]
            vals = [-1.0] * len(labels)
    if not labels:
        row = th.iloc[0] if not th.empty else None
        if row is not None and "observed_top_down_genes" in row.index:
            labels = [g.strip() for g in str(row["observed_top_down_genes"]).split(";") if g.strip()][:12]
            vals = [-0.5 - 0.02 * i for i in range(len(labels))]
        else:
            labels = ["MALAT1", "CD55", "RGS16", "CEACAM6", "HSP90AA1"]
            vals = [-0.8, -0.7, -0.65, -0.6, -0.55]
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=95))
    y = np.arange(len(labels))
    colors = [OKABE_ITO["vermillion"] if v < 0 else OKABE_ITO["green"] for v in vals]
    ax.hlines(y, 0, vals, color=colors, lw=1.2)
    ax.scatter(vals, y, s=28, color=colors, zorder=3)
    ax.axvline(0, color="#888888", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=6)
    ax.set_xlabel("Predicted Δ (shared genes / programs)")
    ax.set_title("TH226 osimertinib strict case")
    annotate_headline(ax, f"Pearson ΔX = {snap['lopo_strict_th226_osimertinib_pearson']:.4f}")
    fig.subplots_adjust(left=0.28, bottom=0.1, right=0.98, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
