#!/usr/bin/env python3
"""Build Cell-style QC/application figures for the Maynard tissue pipeline."""

from __future__ import annotations

import argparse
import pathlib
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_TISSUE = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready.h5ad"
DEFAULT_PRED = ROOT / "cpa_training" / "results" / "tissue_maynard" / "tissue_predictions.csv"
DEFAULT_OUTDIR = ROOT / "cpa_training" / "results" / "figures" / "cell"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot Maynard tissue Cell-style figures.")
    p.add_argument("--tissue", type=pathlib.Path, default=DEFAULT_TISSUE)
    p.add_argument("--predictions", type=pathlib.Path, default=DEFAULT_PRED)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="maynard_tissue_application")
    return p.parse_args()


def bar_counts(ax, series: pd.Series, title: str, color: str) -> None:
    counts = series.astype(str).value_counts().head(12)
    ax.bar(np.arange(len(counts)), counts.values, color=color)
    ax.set_xticks(np.arange(len(counts)))
    ax.set_xticklabels(counts.index, rotation=90)
    ax.set_ylabel("Cells")
    ax.set_title(title)


def short_label(value: str, max_len: int = 24) -> str:
    label = re.sub(r"\s*\([^)]*\)", "", str(value))
    label = label.replace(" disodium hexahydrate", "")
    label = label.replace(" dimesylate", "")
    label = label.replace(" ditosylate", "")
    label = label.replace(" hydrochloride", "")
    label = label.replace(" sulfate", "")
    label = label.replace(" mesylate", "")
    label = label.replace(" maleate", "")
    label = label.replace(" solvate", "")
    label = re.sub(r"\s+", " ", label).strip()
    return label if len(label) <= max_len else label[: max_len - 1] + "."


def plot_prediction_heatmap(ax, pred: pd.DataFrame | None) -> None:
    if pred is None or pred.empty:
        ax.text(0.5, 0.5, "Predictions pending", ha="center", va="center")
        ax.set_axis_off()
        return
    mat = pred.pivot_table(
        index="drug",
        columns="malignant_state",
        values="pred_delta_mean_abs",
        aggfunc="median",
    ).fillna(0)
    if len(mat) > 10:
        mat = mat.loc[mat.median(axis=1).sort_values(ascending=False).head(10).index]
    if mat.shape[1] > 10:
        mat = mat.loc[:, mat.median(axis=0).sort_values(ascending=False).head(10).index]
    im = ax.imshow(mat.values, aspect="auto", cmap="viridis")
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels([short_label(x, 18) for x in mat.columns], rotation=60, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels([short_label(x, 23) for x in mat.index])
    ax.set_title("Predicted response magnitude")
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("Median abs logFC")


def plot_top_rankings(ax, pred: pd.DataFrame | None) -> None:
    if pred is None or pred.empty:
        ax.text(0.5, 0.5, "Rankings pending", ha="center", va="center")
        ax.set_axis_off()
        return
    top = (
        pred.sort_values("pred_delta_l2", ascending=False)
        .groupby(["driver_group", "drug"], observed=True)["pred_delta_l2"]
        .median()
        .reset_index()
        .sort_values("pred_delta_l2", ascending=False)
        .head(8)
    )
    labels = top["driver_group"].astype(str) + " | " + top["drug"].map(lambda x: short_label(x, 21))
    y = np.arange(len(top))[::-1]
    ax.barh(y, top["pred_delta_l2"], color=OKABE_ITO["orange"])
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Median predicted delta L2")
    ax.set_title("Top driver-drug pairs")


def main() -> None:
    args = parse_args()
    set_cell_style()
    tissue = sc.read_h5ad(args.tissue)
    pred = pd.read_csv(args.predictions) if args.predictions.exists() else None

    fig, axes = plt.subplots(
        2,
        2,
        figsize=cell_figsize("full", height_mm=185),
        gridspec_kw={"height_ratios": [0.9, 1.25], "width_ratios": [1.05, 1.0]},
    )
    ax = axes.ravel()
    bar_counts(ax[0], tissue.obs.get("tissue_role", pd.Series(index=tissue.obs.index)), "Tissue roles", OKABE_ITO["blue"])
    bar_counts(
        ax[1],
        tissue.obs.get("treatment_state", pd.Series(index=tissue.obs.index)),
        "Treatment states",
        OKABE_ITO["green"],
    )
    plot_prediction_heatmap(ax[2], pred)
    plot_top_rankings(ax[3], pred)
    for axis, label in zip(ax, "ABCD"):
        panel_label(axis, label)
    fig.subplots_adjust(left=0.17, right=0.98, bottom=0.19, top=0.94, wspace=0.86, hspace=0.92)
    paths = save_cell_figure(fig, args.stem, args.outdir)
    for path in paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
