#!/usr/bin/env python3
"""Panel C — state-stratified heatmap."""

from __future__ import annotations

import re

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_lopo_state
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec3b_maynard_lopo"
LETTER = "C"
SLUG = "state_heatmap"

DRIVER_COLORS = {"EGFR": OKABE_ITO["blue"], "ALK": OKABE_ITO["green"], "KRAS": OKABE_ITO["orange"], "BRAF": OKABE_ITO["vermillion"]}


def _short(s: object, n: int = 16) -> str:
    t = str(s).replace("Interferon/MHC-II (I)", "IFN/MHC").replace("Protein maturation", "Protein mat.")
    return t if len(t) <= n else t[: n - 1] + "."


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("th248_respiration_best_pearson", snap["th248_respiration_best_pearson"])
    state = load_lopo_state()
    sub = state[state["validation_scope"] == "pooled_driver_state_class"].copy()
    patients = ["TH248", "TH231", "TH226", "TH205", "TH227"]
    sub = sub[sub["holdout_patient"].isin(patients)]
    mat = sub.pivot_table(index="holdout_patient", columns="cell_state_clean", values="pearson_delta", aggfunc="median")
    mat = mat.loc[[p for p in patients if p in mat.index]]
    drivers = sub.groupby("holdout_patient")["primary_driver_gene"].first()
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=95))
    im = ax.imshow(mat.values, aspect="auto", cmap="RdBu_r", vmin=-0.2, vmax=0.6)
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels([_short(c) for c in mat.columns], rotation=55, ha="right", fontsize=5)
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels(mat.index)
    for yi, pat in enumerate(mat.index):
        drv = drivers.get(pat, "?")
        ax.scatter(-0.8, yi, s=60, color=DRIVER_COLORS.get(str(drv), "#999999"), marker="s", clip_on=False)
    if "TH248" in mat.index and "Respiration" in mat.columns:
        xi = list(mat.columns).index("Respiration")
        yi = list(mat.index).index("TH248")
        ax.add_patch(plt.Rectangle((xi - 0.5, yi - 0.5), 1, 1, fill=False, edgecolor="black", lw=1.2))
    ax.set_title("State-stratified Pearson ΔX (LOPO)")
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02).set_label("Pearson ΔX")
    annotate_headline(ax, f"TH248 Respiration = {snap['th248_respiration_best_pearson']:.4f}")
    fig.subplots_adjust(left=0.12, bottom=0.28, right=0.92, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
