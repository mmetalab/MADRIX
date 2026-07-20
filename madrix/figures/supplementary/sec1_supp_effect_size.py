"""Supplementary §1 — prediction quality vs perturbation effect size."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import SUPP_DIR
from figures.data_loaders import load_metrics_top20, load_ood_screen

STEM = "sec1_supp_effect_size"


def build_figure():
    metrics = load_metrics_top20()
    screen = load_ood_screen()
    ood = metrics[metrics["split"] == "ood"].copy()
    ood = ood.merge(screen[["drug", "true_mag"]], on="drug", how="inner")
    ood = ood.groupby("drug", as_index=False).agg(
        r2_lfc=("r2_mean_lfc_deg", "median"),
        true_mag=("true_mag", "first"),
    )
    set_cell_style()
    fig, axs = plt.subplots(1, 2, figsize=cell_figsize("full", height_mm=72))

    ax = axs[0]
    ax.scatter(ood["true_mag"], ood["r2_lfc"], s=28, c=OKABE_ITO["blue"], alpha=0.85, edgecolors="white", linewidths=0.3)
    for _, row in ood.iterrows():
        ax.annotate(row["drug"].split("(")[0].strip()[:12], (row["true_mag"], row["r2_lfc"]), fontsize=5, alpha=0.8)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_xlabel("True mean |logFC| (effect magnitude)")
    ax.set_ylabel("R² logFC (top-20 DEG)")
    ax.set_title("OOD drugs: accuracy vs effect size")
    panel_label(ax, "A")

    ax = axs[1]
    ood["tertile"] = pd.qcut(ood["true_mag"], 3, labels=["Low", "Mid", "High"])
    data = [ood.loc[ood["tertile"] == t, "r2_lfc"].values for t in ["Low", "Mid", "High"]]
    bp = ax.boxplot(data, tick_labels=["Low", "Mid", "High"], patch_artist=True, widths=0.55)
    for patch in bp["boxes"]:
        patch.set_facecolor(OKABE_ITO["vermillion"])
        patch.set_alpha(0.65)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_xlabel("Effect magnitude tertile")
    ax.set_ylabel("R² logFC")
    ax.set_title("OOD accuracy by effect-size bin")
    panel_label(ax, "B")
    fig.subplots_adjust(wspace=0.35)
    return fig


def build_and_save(outdir: pathlib.Path = SUPP_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    fig = build_figure()
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths
