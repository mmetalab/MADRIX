#!/usr/bin/env python3
"""Panel F — per-patient TN/TX stacked bars."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.panels_v2.export_panel import save_panel
from figures.panels_v2.sec3a.maynard_shared import load_cohort_context

STEM = "sec3a_maynard_cohort"
LETTER = "F"
SLUG = "patient_tx_stack"

TX_ORDER = ["TN", "TX", "unknown"]
TX_COLORS = {k: c for k, c in zip(TX_ORDER, [OKABE_ITO["green"], OKABE_ITO["orange"], "#AAAAAA"])}


def build(assert_metrics: bool = True):
    ctx = load_cohort_context()
    obs = ctx["obs"]
    patient_col = ctx["patient_col"]
    mal = obs[obs["cell_type_clean"].astype(str) == "Malignant"].copy()
    if "treatment_state" not in mal.columns:
        mal["treatment_state"] = "unknown"
    patients = sorted(mal[patient_col].astype(str).unique())
    matrix = []
    for pat in patients:
        sub = mal[mal[patient_col].astype(str) == pat]
        counts = sub["treatment_state"].astype(str).value_counts()
        matrix.append([counts.get(k, 0) for k in TX_ORDER])
    mat = np.array(matrix, dtype=float)
    fracs = mat / mat.sum(axis=1, keepdims=True)
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=72))
    x = np.arange(len(patients))
    bottom = np.zeros(len(patients))
    for j, status in enumerate(TX_ORDER):
        ax.bar(x, fracs[:, j], bottom=bottom, color=TX_COLORS[status], width=0.7, label=status)
        bottom += fracs[:, j]
    ax.set_xticks(x)
    ax.set_xticklabels(patients, rotation=45, ha="right", fontsize=6)
    ax.set_ylabel("Fraction malignant")
    ax.set_title("Treatment status by patient")
    ax.legend(frameon=False, fontsize=6, loc="upper right")
    fig.subplots_adjust(left=0.14, bottom=0.22, right=0.98, top=0.88)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
