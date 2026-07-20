#!/usr/bin/env python3
"""Panel F — MoLFormer vs Morgan OOD ablation (sci-Plex)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import RESULTS, load_metrics_top20
from figures.metrics_contract import CANONICAL, assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec1_sciplex_chemistry"
LETTER = "F"
SLUG = "molformer_vs_morgan"


def _ood_median(metrics: pd.DataFrame) -> float:
    ood = metrics[(metrics["split"] == "ood") & (metrics["n_top"] == 20)]
    return float(ood["r2_mean_lfc_deg"].median())


def build(assert_metrics: bool = True):
    mol = load_metrics_top20()
    morgan_path = RESULTS / "sciplex_morgan_metrics.csv"
    if not morgan_path.exists():
        raise FileNotFoundError(f"Missing {morgan_path}; run run_sciplex_morgan_ablation.py")
    morgan = pd.read_csv(morgan_path)
    morgan = morgan[morgan["n_top"] == 20].copy()
    mol_med = _ood_median(mol)
    morgan_med = _ood_median(morgan)
    if assert_metrics and "sci_plex_morgan_ood_logfc_median" in CANONICAL:
        assert_approx("sci_plex_ood_logfc_median", mol_med)
        assert_approx("sci_plex_morgan_ood_logfc_median", morgan_med)
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=72))
    labels = ["MoLFormer\n(150 ep)", "Morgan\n(25 ep)"]
    vals = [mol_med, morgan_med]
    colors = [OKABE_ITO["blue"], OKABE_ITO["vermillion"]]
    bars = ax.bar(np.arange(2), vals, color=colors, width=0.55)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_xticks(np.arange(2))
    ax.set_xticklabels(labels, fontsize=7)
    ax.set_ylabel("Median R² logFC (OOD, top-20 DEG)")
    ax.set_title("Drug representation ablation")
    for bar, val in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2, val + 0.02, f"{val:.3f}", ha="center", fontsize=7)
    annotate_headline(ax, f"Δ = {mol_med - morgan_med:+.3f}")
    fig.subplots_adjust(left=0.20, bottom=0.18, right=0.98, top=0.88)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
