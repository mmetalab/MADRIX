"""Supplementary §1 — split benchmark (R² and Pearson logFC by split)."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import SUPP_DIR
from figures.data_loaders import load_metrics_top20
from figures.metrics_contract import assert_approx
from figures.data_loaders import compute_snapshot_metrics
from figures.prediction_utils import split_pearson_table

STEM = "sec1_supp_split_benchmark"


def build_figure():
    metrics = load_metrics_top20()
    pearson_df = split_pearson_table(n_top=20)
    set_cell_style()
    fig, axs = plt.subplots(1, 3, figsize=cell_figsize("full", height_mm=72))
    split_order = ["train", "valid", "ood"]
    split_labels = ["Random\n(train)", "Valid", "Unseen\ncompound (OOD)"]
    colors = [OKABE_ITO["blue"], OKABE_ITO["sky_blue"], OKABE_ITO["orange"]]

    # A: condition-level R² logFC
    ax = axs[0]
    data = [metrics.loc[metrics["split"] == s, "r2_mean_lfc_deg"].dropna().values for s in split_order]
    bp = ax.boxplot(data, tick_labels=split_labels, patch_artist=True, widths=0.55)
    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_ylabel("R² logFC (top-20 DEG)")
    ax.set_title("Per condition")
    panel_label(ax, "A")

    # B: in-compounds (median per drug)
    ax = axs[1]
    comp = metrics.groupby(["split", "drug"], observed=True)["r2_mean_lfc_deg"].median().reset_index()
    data = [comp.loc[comp["split"] == s, "r2_mean_lfc_deg"].dropna().values for s in split_order]
    bp = ax.boxplot(data, tick_labels=split_labels, patch_artist=True, widths=0.55)
    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_ylabel("R² logFC (median per drug)")
    ax.set_title("In compounds")
    panel_label(ax, "B")

    # C: Pearson logFC from predictions
    ax = axs[2]
    data = [pearson_df.loc[pearson_df["split"] == s, "pearson_lfc"].dropna().values for s in split_order]
    bp = ax.boxplot(data, tick_labels=split_labels, patch_artist=True, widths=0.55)
    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_ylabel("Pearson logFC (top-20 DEG)")
    ax.set_title("Pearson of logFC")
    panel_label(ax, "C")
    fig.subplots_adjust(wspace=0.38)
    return fig


def build_and_save(outdir: pathlib.Path = SUPP_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    if assert_metrics:
        snap = compute_snapshot_metrics()
        assert_approx("sci_plex_ood_logfc_median", snap["sci_plex_ood_logfc_median"])
    fig = build_figure()
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths
