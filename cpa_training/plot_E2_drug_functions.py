#!/usr/bin/env python3
"""Figure E2 — drug functions: MOA distributions + physicochemical space.

Reads `datasets/drug_features/drug_table.parquet` and produces a 4-panel Cell-width
figure summarizing compound libraries for sci-Plex 3 and Tahoe-100M.
"""

from __future__ import annotations

import argparse
import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_DRUG_TABLE = ROOT / "datasets" / "drug_features" / "drug_table.parquet"
DEFAULT_OUTDIR = ROOT / "datasets" / "exploration"

SCIPLEX_COLOR = OKABE_ITO["sky_blue"]
TAHOE_COLOR = OKABE_ITO["reddish_purple"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot E2 drug characterization.")
    p.add_argument("--drug-table", type=pathlib.Path, default=DEFAULT_DRUG_TABLE)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="fig_E2_drug_characterization")
    p.add_argument("--top-n", type=int, default=10)
    return p.parse_args()


def load_drugs(path: pathlib.Path) -> pd.DataFrame:
    d = pd.read_parquet(path)
    return d[d["dataset"].isin(["sci-Plex 3", "Tahoe-100M"])].copy()


def plot_moa_bars(ax, df: pd.DataFrame, dataset: str, color: str, top_n: int, title: str) -> None:
    sub = df[(df["dataset"] == dataset) & (df["moa_norm"] != "unclear")]
    n_unclear = int(((df["dataset"] == dataset) & (df["moa_norm"] == "unclear")).sum())
    counts = sub["moa_norm"].value_counts().head(top_n)
    y = np.arange(len(counts))
    ax.barh(y, counts.values, color=color, height=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels(counts.index, fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel("# drugs")
    ax.set_title(title, fontsize=7)
    ax.text(0.98, 0.02, f"{n_unclear} 'unclear' omitted", transform=ax.transAxes, fontsize=5.5, ha="right", va="bottom", color="#777777")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def plot_mw_distribution(ax, df: pd.DataFrame) -> None:
    sp = df[df["dataset"] == "sci-Plex 3"]["MolWt"].dropna()
    th = df[df["dataset"] == "Tahoe-100M"]["MolWt"].dropna()
    bins = np.linspace(0, 1500, 60)
    ax.hist(sp, bins=bins, density=True, alpha=0.65, color=SCIPLEX_COLOR, label=f"sci-Plex 3 (n={len(sp)})")
    ax.hist(th, bins=bins, density=True, alpha=0.55, color=TAHOE_COLOR, label=f"Tahoe-100M (n={len(th)})")
    ax.axvline(500, color="#888888", ls="--", lw=0.8, label="Lipinski MW = 500")
    ax.set_xlabel("Molecular weight (Da)")
    ax.set_ylabel("Density")
    ax.set_title("Molecular weight distribution", fontsize=7)
    ax.legend(frameon=False, fontsize=6)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def plot_chemical_space(ax, df: pd.DataFrame) -> None:
    sp = df[df["dataset"] == "sci-Plex 3"]
    th = df[df["dataset"] == "Tahoe-100M"]
    ax.scatter(th["MolWt"], th["LogP"], s=10, color=TAHOE_COLOR, alpha=0.6, linewidth=0, label="Tahoe-100M")
    ax.scatter(sp["MolWt"], sp["LogP"], s=10, color=SCIPLEX_COLOR, alpha=0.7, linewidth=0, label="sci-Plex 3")
    ax.axvline(500, color="#888888", ls=":", lw=0.7)
    ax.axhline(5, color="#888888", ls=":", lw=0.7)
    ax.set_xlabel("Molecular weight (Da)")
    ax.set_ylabel("cLogP")
    ax.set_title("Chemical space (MW vs cLogP)", fontsize=7)
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def build_figure(df: pd.DataFrame, top_n: int) -> plt.Figure:
    set_cell_style()
    fig, axs = plt.subplots(2, 2, figsize=cell_figsize("full", height_mm=130))
    plot_moa_bars(axs[0, 0], df, "sci-Plex 3", SCIPLEX_COLOR, top_n, "sci-Plex 3 — MOA")
    plot_moa_bars(axs[0, 1], df, "Tahoe-100M", TAHOE_COLOR, top_n, "Tahoe-100M — MOA")
    plot_mw_distribution(axs[1, 0], df)
    plot_chemical_space(axs[1, 1], df)
    for ax, label in zip(axs.ravel(), "ABCD"):
        panel_label(ax, label)
    fig.subplots_adjust(hspace=0.55, wspace=0.45)
    return fig


def main() -> None:
    args = parse_args()
    df = load_drugs(args.drug_table)
    fig = build_figure(df, args.top_n)
    paths = save_cell_figure(fig, args.stem, outdir=args.outdir)
    plt.close(fig)
    for path in paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
