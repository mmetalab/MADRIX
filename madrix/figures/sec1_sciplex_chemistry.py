#!/usr/bin/env python3
"""Figure 2 — sci-Plex chemistry / OOD generalization."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import MAIN_DIR
from figures.data_loaders import compute_snapshot_metrics, load_metrics_top20, load_ood_screen
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline, bar_value_labels
from sciplex_plot_utils import drug_r2_median

STEM = "sec1_sciplex_chemistry"
HDAC_CASES = [
    ("Pracinostat (SB939)", "Pracinostat"),
    ("Dacinostat (LAQ824)", "Dacinostat"),
    ("Givinostat (ITF2357)", "Givinostat"),
]


def _plot_split_bars(ax, df: pd.DataFrame, ood_median: float) -> None:
    order = ["train", "valid", "ood"]
    colors = [OKABE_ITO["blue"], OKABE_ITO["sky_blue"], OKABE_ITO["orange"]]
    medians = [df.loc[df["split"] == s, "r2_mean_lfc_deg"].median() for s in order]
    x = np.arange(len(order))
    ax.bar(x, medians, color=colors, width=0.6)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(["Train", "Valid", "OOD"])
    ax.set_ylabel("Median R² logFC (top-20)")
    ax.set_title("Split performance")
    ax.set_ylim(-1.0, 1.05)
    annotate_headline(ax, f"OOD median = {ood_median:.4f}")
    bar_value_labels(ax, medians, x)


def _plot_mean_r2(ax, df: pd.DataFrame) -> None:
    order = ["train", "valid", "ood"]
    medians = [df.loc[df["split"] == s, "r2_mean_deg"].median() for s in order]
    x = np.arange(len(order))
    ax.bar(x, medians, color=OKABE_ITO["green"], width=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(["Train", "Valid", "OOD"])
    ax.set_ylabel("Median R² mean (top-20)")
    ax.set_title("Reconstruction")
    ymin = min(0.8, min(medians) - 0.05)
    ax.set_ylim(ymin, 1.0)


def _plot_hdac_exemplars(ax, df: pd.DataFrame, snap: dict) -> None:
    vals, labels = [], []
    for drug, short in HDAC_CASES:
        val = drug_r2_median(df, drug, split="ood")
        if val is None:
            continue
        vals.append(val)
        labels.append(short)
    if not vals:
        ax.text(0.5, 0.5, "HDAC exemplars pending", ha="center", va="center")
        ax.set_axis_off()
        return
    x = np.arange(len(vals))
    colors = [OKABE_ITO["green"], OKABE_ITO["sky_blue"], OKABE_ITO["blue"]][: len(vals)]
    ax.bar(x, vals, color=colors, width=0.55)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=0)
    ax.set_ylabel("R² logFC")
    ax.set_title("OOD HDAC exemplars")
    ax.set_ylim(min(-0.1, min(vals) - 0.05), 1.05)
    bar_value_labels(ax, vals, x, fmt="{:.3f}")


def _plot_effect_screen(ax, screen: pd.DataFrame, r: float) -> None:
    ax.scatter(screen["true_mag"], screen["pred_mag"], s=22, color=OKABE_ITO["blue"], alpha=0.9, linewidth=0)
    lims = [0, max(screen["true_mag"].max(), screen["pred_mag"].max()) * 1.08]
    ax.plot(lims, lims, "--", color="#888888", lw=0.7)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("True mean |logFC|")
    ax.set_ylabel("Predicted mean |logFC|")
    ax.set_title(f"OOD effect screen (r = {r:.4f})")
    annotate_headline(ax, f"r = {r:.4f} · n = {len(screen)} drugs")


def build_figure(df: pd.DataFrame | None = None, screen: pd.DataFrame | None = None, snap: dict | None = None):
    df = load_metrics_top20() if df is None else df
    screen = load_ood_screen() if screen is None else screen
    snap = compute_snapshot_metrics() if snap is None else snap
    set_cell_style()
    fig, axes = plt.subplots(2, 2, figsize=cell_figsize("full", height_mm=120))
    _plot_split_bars(axes[0, 0], df, snap["sci_plex_ood_logfc_median"])
    _plot_mean_r2(axes[0, 1], df)
    _plot_hdac_exemplars(axes[1, 0], df, snap)
    _plot_effect_screen(axes[1, 1], screen, snap["ood_effect_magnitude_pearson_r"])
    for ax, label in zip(axes.ravel(), "ABCD"):
        panel_label(ax, label)
    fig.subplots_adjust(hspace=0.55, wspace=0.45)
    return fig, snap


def build_and_save(outdir: pathlib.Path = MAIN_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("sci_plex_ood_logfc_median", snap["sci_plex_ood_logfc_median"])
        assert_approx("givinostat_10uM_ood_logfc_r2", snap["givinostat_10uM_ood_logfc_r2"])
        assert_approx("pracinostat_10uM_ood_logfc_r2", snap["pracinostat_10uM_ood_logfc_r2"])
        assert_approx("dacinostat_10uM_ood_logfc_r2", snap["dacinostat_10uM_ood_logfc_r2"])
        assert_approx("ood_effect_magnitude_pearson_r", snap["ood_effect_magnitude_pearson_r"])
    fig, _ = build_figure(snap=snap)
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths


if __name__ == "__main__":
    for p in build_and_save():
        print(f"wrote {p}")
