#!/usr/bin/env python3
"""Figure E2 — drug MOA distributions.

Reads `datasets/drug_features/drug_table.parquet` and produces two one-panel
Cell-style bar plots, one for sci-Plex 3 and one for Tahoe-100M. Missing or
unclear MOA annotations and aggregate Other categories are excluded from these
MOA-only panels.
"""

from __future__ import annotations

import argparse
import pathlib

import matplotlib.pyplot as plt
import pandas as pd

from madrix.scripts.common.cell_figure_style import (
    EXPLORATION_FONT_PT,
    OKABE_ITO,
    nature_figsize,
    save_cell_figure,
    set_cell_style,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_DRUG_TABLE = ROOT / "datasets" / "drug_features" / "drug_table.parquet"
DEFAULT_OUTDIR = ROOT / "datasets" / "exploration" / "primary"

SCIPLEX_COLOR = OKABE_ITO["sky_blue"]
TAHOE_COLOR = OKABE_ITO["reddish_purple"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot E2 annotated MOA bar plots.")
    p.add_argument("--drug-table", type=pathlib.Path, default=DEFAULT_DRUG_TABLE)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem-sciplex", default="fig_E2_sciplex_moa")
    p.add_argument("--stem-tahoe", default="fig_E2_tahoe_moa")
    p.add_argument("--top-n", type=int, default=12, help="Top annotated MOA categories to show.")
    return p.parse_args()


def load_drugs(path: pathlib.Path) -> pd.DataFrame:
    d = pd.read_parquet(path)
    return d[d["dataset"].isin(["sci-Plex 3", "Tahoe-100M"])].copy()


def normalized_moa(values: pd.Series) -> pd.Series:
    moa = values.fillna("").astype(str).str.strip()
    missing = moa.str.lower().isin({"", "unclear", "unknown", "none", "nan"})
    return moa.mask(missing, "Unknown")


def moa_counts_for_plot(df: pd.DataFrame, dataset: str, top_n: int) -> pd.Series:
    sub = df[df["dataset"] == dataset].copy()
    counts = normalized_moa(sub["moa_norm"]).value_counts()
    counts = counts.drop("Unknown", errors="ignore")
    keep = ~counts.index.to_series().str.lower().str.startswith("other")
    counts = counts.loc[keep]
    return counts.head(top_n).copy()


ACRONYMS = {
    "abl": "ABL",
    "akt": "AKT",
    "adp": "ADP",
    "cdk": "CDK",
    "cox": "COX",
    "dna": "DNA",
    "egfr": "EGFR",
    "erbb": "ERBB",
    "gsk3": "GSK3",
    "hdac": "HDAC",
    "hif": "HIF",
    "hsp90": "HSP90",
    "jak": "JAK",
    "mapk": "MAPK",
    "mek": "MEK",
    "mtor": "mTOR",
    "pi3k": "PI3K",
    "pkc": "PKC",
    "raf": "RAF",
    "ras": "RAS",
    "ret": "RET",
    "rtk": "RTK",
    "stat": "STAT",
    "tk": "TK",
}

SPELLING_FIXES = {
    "activitiy": "Activity",
    "cyclooxigenase": "Cyclooxygenase",
    "lypoxigenase": "Lipoxygenase",
    "rybosilation": "Ribosylation",
    "toposiomerase": "Topoisomerase",
}


def format_moa_label(label: str) -> str:
    def fmt_piece(piece: str) -> str:
        lower = piece.lower()
        if lower in SPELLING_FIXES:
            return SPELLING_FIXES[lower]
        if lower in ACRONYMS:
            return ACRONYMS[lower]
        return lower.capitalize()

    def fmt_token(token: str) -> str:
        if "/" in token:
            return "/".join(fmt_token(part) for part in token.split("/"))
        if "-" in token:
            return "-".join(fmt_token(part) for part in token.split("-"))
        return fmt_piece(token)

    return " ".join(fmt_token(token) for token in str(label).split())


def plot_moa_bars(ax, counts: pd.Series, color: str) -> None:
    labels = counts.index.tolist()
    y = range(len(labels))
    ax.barh(list(y), counts.values, color=color, height=0.7)
    ax.set_yticks(list(y))
    ax.set_yticklabels([format_moa_label(label) for label in labels], fontsize=EXPLORATION_FONT_PT)
    ax.invert_yaxis()
    ax.set_xlabel("# Drugs")
    xmax = max(counts.max() * 1.12, counts.max() + 2)
    ax.set_xlim(0, xmax)
    for yi, value in zip(y, counts.values):
        ax.text(
            value + xmax * 0.012,
            yi,
            str(int(value)),
            va="center",
            ha="left",
            fontsize=EXPLORATION_FONT_PT,
            color="0.25",
        )
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def build_moa_figure(df: pd.DataFrame, dataset: str, color: str, top_n: int) -> plt.Figure:
    set_cell_style(font_size=EXPLORATION_FONT_PT)
    counts = moa_counts_for_plot(df, dataset, top_n)
    # Nature single-column (half page) width; compact height for composite layout.
    height_mm = max(58, 4.2 * len(counts) + 18)
    fig, ax = plt.subplots(figsize=nature_figsize("single", height_mm=height_mm))
    plot_moa_bars(ax, counts, color)
    ax.set_title(f"{dataset} Drug MOA Distribution", fontsize=EXPLORATION_FONT_PT, pad=4)
    fig.subplots_adjust(left=0.42, right=0.92, bottom=0.14, top=0.88)
    return fig


def main() -> None:
    args = parse_args()
    df = load_drugs(args.drug_table)
    figures = [
        (build_moa_figure(df, "sci-Plex 3", SCIPLEX_COLOR, args.top_n), args.stem_sciplex),
        (build_moa_figure(df, "Tahoe-100M", TAHOE_COLOR, args.top_n), args.stem_tahoe),
    ]
    for fig, stem in figures:
        paths = save_cell_figure(fig, stem, outdir=args.outdir)
        plt.close(fig)
        for path in paths:
            print(f"wrote {path}")


if __name__ == "__main__":
    main()
