#!/usr/bin/env python3
"""Cell-style Figure 2: sci-Plex 3 A549 OOD benchmark composite."""

from __future__ import annotations

import argparse
import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from sciplex_plot_utils import DEFAULT_SCREEN, drug_r2_median, load_ood_screen

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_METRICS = ROOT / "madrix" / "results" / "metrics.csv"
from figure_registry import MAIN_DIR as DEFAULT_OUTDIR


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot sci-Plex Cell-style composite figure.")
    p.add_argument("--metrics", type=pathlib.Path, default=DEFAULT_METRICS)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="sec1_sciplex_chemistry")
    p.add_argument("--screen", type=pathlib.Path, default=DEFAULT_SCREEN)
    return p.parse_args()


def load_metrics(path: pathlib.Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    return df[df["n_top"] == 20].copy()


def plot_split_bars(ax, df: pd.DataFrame) -> None:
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
    ax.set_ylim(-1.0, 1.0)


def plot_case_studies(ax, df: pd.DataFrame) -> None:
    cases = [
        ("Pracinostat", "OOD HDAC\n(top)"),
        ("Dacinostat", "OOD HDAC"),
        ("Givinostat", "OOD HDAC"),
    ]
    vals = []
    labels = []
    for drug, label in cases:
        val = drug_r2_median(df, drug, split="ood")
        if val is None:
            continue
        vals.append(val)
        labels.append(label)
    if not vals:
        ax.text(0.5, 0.5, "Case studies pending", ha="center", va="center")
        ax.set_axis_off()
        return
    x = np.arange(len(vals))
    colors = [OKABE_ITO["green"], OKABE_ITO["sky_blue"], OKABE_ITO["blue"]][: len(vals)]
    ax.bar(x, vals, color=colors, width=0.55)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("R² logFC")
    ax.set_title("OOD HDAC exemplars")
    ax.set_ylim(0, 1.0)


def plot_effect_magnitude(ax, screen_path: pathlib.Path = DEFAULT_SCREEN) -> None:
    screen = load_ood_screen(screen_path)
    r = float(screen["pearson_r"].iloc[0]) if "pearson_r" in screen.columns else float(
        np.corrcoef(screen["true_mag"], screen["pred_mag"])[0, 1]
    )
    ax.scatter(screen["true_mag"], screen["pred_mag"], s=22, color=OKABE_ITO["blue"], alpha=0.9, linewidth=0)
    lims = [0, max(screen["true_mag"].max(), screen["pred_mag"].max()) * 1.08]
    ax.plot(lims, lims, "--", color="#888888", lw=0.7)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("True mean |logFC|")
    ax.set_ylabel("Predicted mean |logFC|")
    ax.set_title(f"OOD effect screen (r = {r:.4f})")
    ax.text(0.05, 0.92, f"n = {len(screen)} OOD drugs", transform=ax.transAxes, fontsize=6)


def plot_mean_r2(ax, df: pd.DataFrame) -> None:
    order = ["train", "valid", "ood"]
    medians = [df.loc[df["split"] == s, "r2_mean_deg"].median() for s in order]
    x = np.arange(len(order))
    ax.bar(x, medians, color=OKABE_ITO["green"], width=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(["Train", "Valid", "OOD"])
    ax.set_ylabel("Median R² mean (top-20)")
    ax.set_title("Reconstruction")
    ax.set_ylim(0.85, 1.0)


def build_figure(df: pd.DataFrame, screen_path: pathlib.Path = DEFAULT_SCREEN):
    set_cell_style()
    fig, axes = plt.subplots(2, 2, figsize=cell_figsize("full", height_mm=120))
    plot_split_bars(axes[0, 0], df)
    plot_mean_r2(axes[0, 1], df)
    plot_case_studies(axes[1, 0], df)
    plot_effect_magnitude(axes[1, 1], screen_path)
    for ax, label in zip(axes.ravel(), "ABCD"):
        panel_label(ax, label)
    fig.subplots_adjust(hspace=0.55, wspace=0.45)
    return fig


def main() -> None:
    import warnings

    warnings.warn(
        "plot_sciplex_cell_figure.py is deprecated; use figures/sec1_sciplex_chemistry.py",
        DeprecationWarning,
        stacklevel=1,
    )
    args = parse_args()
    df = load_metrics(args.metrics)
    fig = build_figure(df, args.screen)
    paths = save_cell_figure(fig, args.stem, outdir=args.outdir)
    plt.close(fig)
    for path in paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
