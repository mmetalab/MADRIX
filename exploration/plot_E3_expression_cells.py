#!/usr/bin/env python3
"""Figure E3b — Tahoe-100M cell-level expression UMAP by mutation context.

Primary build writes one Cell-style figure:
- Tahoe-100M lung expression UMAP colored by KRAS/STK11/TP53 mutation context,
  with cell-line names and driver burden labeled at cluster centroids.

Pass `--include-supporting` to also write sci-Plex/Tahoe MOA expression UMAPs.
"""

from __future__ import annotations

import argparse
import pathlib

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from madrix.scripts.common.cell_figure_style import (
    EXPLORATION_ANNOTATION_PT,
    EXPLORATION_FONT_PT,
    OKABE_ITO,
    cell_figsize,
    nature_figsize,
    save_cell_figure,
    set_cell_style,
)
from exploration_umap_utils import (
    MUTATION_CONTEXT_COLORS,
    compute_expression_umap,
    label_centroids,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_SCIPLEX = ROOT / "datasets" / "sciplex3_a549_cpa.h5ad"
DEFAULT_TAHOE = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUTDIR = ROOT / "datasets" / "exploration" / "primary"

KEY_MOA = [
    "Epigenetic regulation",
    "Cell cycle regulation",
    "JAK/STAT signaling",
    "Tyrosine kinase signaling",
    "DNA damage & DNA repair",
    "HIF signaling",
    "Antioxidant",
    "Vehicle",
]

MOA_COLORS = {
    "Epigenetic regulation": OKABE_ITO["orange"],
    "Cell cycle regulation": OKABE_ITO["green"],
    "JAK/STAT signaling": OKABE_ITO["blue"],
    "Tyrosine kinase signaling": OKABE_ITO["reddish_purple"],
    "DNA damage & DNA repair": OKABE_ITO["vermillion"],
    "HIF signaling": OKABE_ITO["sky_blue"],
    "Antioxidant": OKABE_ITO["yellow"],
    "Vehicle": "#666666",
    "Other MOA": "#D9D9D9",
}

TAHOE_KEY_MOA = [
    "DNA synthesis/repair inhibitor",
    "Other TK inhibitor",
    "Cyclooxygenase inhibitor",
    "JAK/STAT inhibitor",
    "Adrenoceptor agonist",
    "EGFR/ERBB inhibitor",
    "MTOR inhibitor",
    "HDAC inhibitor",
    "Microtubule inhibitor",
]

TAHOE_MOA_COLORS = {
    "DNA synthesis/repair inhibitor": OKABE_ITO["blue"],
    "Other TK inhibitor": OKABE_ITO["orange"],
    "Cyclooxygenase inhibitor": OKABE_ITO["green"],
    "JAK/STAT inhibitor": OKABE_ITO["reddish_purple"],
    "Adrenoceptor agonist": OKABE_ITO["sky_blue"],
    "EGFR/ERBB inhibitor": OKABE_ITO["vermillion"],
    "MTOR inhibitor": "#8A63D2",
    "HDAC inhibitor": "#B8860B",
    "Microtubule inhibitor": "#1B9E77",
    "Other MOA": "#BDBDBD",
    "Unannotated": "#E8E8E8",
    "Control": "#666666",
}

ACRONYMS = {
    "dna": "DNA",
    "egfr": "EGFR",
    "erbb": "ERBB",
    "hdac": "HDAC",
    "jak": "JAK",
    "moa": "MOA",
    "mtor": "mTOR",
    "stat": "STAT",
    "tk": "TK",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot E3 one-panel expression UMAPs.")
    p.add_argument("--sciplex", type=pathlib.Path, default=DEFAULT_SCIPLEX)
    p.add_argument("--tahoe", type=pathlib.Path, default=DEFAULT_TAHOE)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem-tahoe-mutation", default="fig_E3_tahoe_mutation_context_umap")
    p.add_argument("--include-supporting", action="store_true", help="Also write sci-Plex/Tahoe MOA expression UMAPs.")
    p.add_argument("--stem-sciplex", default="fig_E3_sciplex_moa_umap")
    p.add_argument("--stem-tahoe", default="fig_E3_tahoe_moa_umap")
    p.add_argument("--sciplex-subsample", type=int, default=45000)
    return p.parse_args()


def compute_umap(adata: sc.AnnData, max_cells: int | None = None, seed: int = 0) -> sc.AnnData:
    # Primary Tahoe mutation UMAP uses opened layout; sci-Plex MOA keeps moderate params
    if max_cells is None:
        return compute_expression_umap(
            adata,
            max_cells=None,
            seed=seed,
            n_pcs=50,
            n_neighbors=30,
            min_dist=0.35,
            spread=1.5,
        )
    return compute_expression_umap(
        adata,
        max_cells=max_cells,
        seed=seed,
        n_pcs=50,
        n_neighbors=15,
        min_dist=0.3,
        spread=1.0,
    )


def format_moa_label(label: str) -> str:
    def fmt_piece(piece: str) -> str:
        lower = piece.lower()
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


def load_line_mutations(th: sc.AnnData) -> pd.DataFrame:
    names = list(th.uns["mutation_feature_names"])
    mut = pd.DataFrame(np.asarray(th.obsm["mutation_features"]), columns=names)
    mut["cell_name"] = th.obs["cell_name"].astype(str).values
    return mut.drop_duplicates("cell_name").set_index("cell_name")


def mutation_context(row: pd.Series) -> str:
    kras = bool(row.get("KRAS", 0))
    stk11 = bool(row.get("STK11", 0))
    tp53 = bool(row.get("TP53", 0))
    if kras and stk11 and tp53:
        return "KRAS/STK11/TP53"
    if kras and stk11:
        return "KRAS/STK11"
    if kras and tp53:
        return "KRAS/TP53"
    if kras:
        return "KRAS other"
    return "KRAS WT"


def build_sciplex_moa_umap(sp: sc.AnnData) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    moa = sp.obs["pathway_level_1"].astype(str)
    present_keys = [label for label in KEY_MOA if label in set(moa)]
    plot_label = moa.where(moa.isin(present_keys), "Other MOA")

    other = plot_label == "Other MOA"
    ax.scatter(
        sp.obsm["X_umap"][other, 0],
        sp.obsm["X_umap"][other, 1],
        s=2,
        color=MOA_COLORS["Other MOA"],
        alpha=0.22,
        linewidth=0,
        label="Other MOA",
        rasterized=True,
    )
    for label in present_keys:
        mask = plot_label == label
        ax.scatter(
            sp.obsm["X_umap"][mask, 0],
            sp.obsm["X_umap"][mask, 1],
            s=2,
            color=MOA_COLORS[label],
            alpha=0.58,
            linewidth=0,
            label=label,
            rasterized=True,
        )

    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title("sci-Plex 3 A549 Expression UMAP by Key Drug MOA", pad=5)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=3, fontsize=6)
    fig.subplots_adjust(left=0.10, right=0.74, bottom=0.12, top=0.90)
    return fig


def tahoe_moa_labels(th: sc.AnnData) -> np.ndarray:
    raw = th.obs["moa-fine"].astype("string").fillna("").str.strip()
    lower = raw.str.lower()
    labels = raw.copy()
    labels[lower.isin({"", "unclear", "unknown", "none", "nan"})] = "Unannotated"
    if "drug" in th.obs:
        drug = th.obs["drug"].astype("string").fillna("").str.lower()
        labels[drug.str.contains("dmso", na=False)] = "Control"
    labels[~labels.isin(TAHOE_KEY_MOA + ["Unannotated", "Control"])] = "Other MOA"
    return labels.to_numpy()


def build_tahoe_moa_umap(th: sc.AnnData) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    lines = th.obs["cell_name"].astype(str)
    moa = tahoe_moa_labels(th)
    plot_order = ["Unannotated", "Other MOA", "Control", *[label for label in TAHOE_KEY_MOA if label in set(moa)]]

    for label in plot_order:
        mask = moa == label
        if not np.any(mask):
            continue
        ax.scatter(
            th.obsm["X_umap"][mask, 0],
            th.obsm["X_umap"][mask, 1],
            s=3 if label not in {"Unannotated", "Other MOA"} else 2,
            color=TAHOE_MOA_COLORS[label],
            alpha=0.16 if label == "Unannotated" else 0.28 if label == "Other MOA" else 0.78,
            linewidth=0,
            label=format_moa_label(label),
            rasterized=True,
        )

    for line in sorted(lines.unique()):
        mask = (lines == line).to_numpy()
        coords = th.obsm["X_umap"][mask]
        ax.text(
            coords[:, 0].mean(),
            coords[:, 1].mean(),
            line,
            ha="center",
            va="center",
            fontsize=5.5,
            fontweight="bold",
            color="black",
            path_effects=[pe.withStroke(linewidth=2.0, foreground="white")],
        )

    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title("Tahoe-100M Lung Expression UMAP by Drug MOA", pad=5)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=3, fontsize=5.5)
    fig.subplots_adjust(left=0.10, right=0.72, bottom=0.12, top=0.90)
    return fig


def build_tahoe_mutation_context_umap(th: sc.AnnData, line_mut: pd.DataFrame) -> plt.Figure:
    """Nature double-column Tahoe expression UMAP."""
    set_cell_style(font_size=EXPLORATION_FONT_PT, line_width=0.75)
    fig, ax = plt.subplots(figsize=nature_figsize("double", height_mm=78))
    lines = th.obs["cell_name"].astype(str)
    line_to_context = {line: mutation_context(row) for line, row in line_mut.iterrows()}
    contexts = lines.map(line_to_context).to_numpy()

    for label, color in MUTATION_CONTEXT_COLORS.items():
        mask = contexts == label
        if not np.any(mask):
            continue
        ax.scatter(
            th.obsm["X_umap"][mask, 0],
            th.obsm["X_umap"][mask, 1],
            s=0.5,
            color=color,
            alpha=0.40,
            linewidth=0,
            label=label,
            rasterized=True,
            zorder=2,
        )

    uniq_lines = sorted(lines.unique())
    labels = []
    for line in uniq_lines:
        burden = int(line_mut.loc[line].sum()) if line in line_mut.index else 0
        labels.append(f"{line}\n{burden} drivers")
    label_centroids(
        ax,
        th.obsm["X_umap"],
        labels,
        groups=lines.to_numpy(),
        fontsize=EXPLORATION_ANNOTATION_PT,
        offset_scale=0.025,
        leader=False,
        mark_centroid=False,
        halo=False,
        max_offset_scale=0.04,
        fontweight="normal",
    )

    ax.tick_params(
        axis="both",
        which="major",
        length=3.0,
        width=0.7,
        direction="out",
        bottom=True,
        left=True,
        labelbottom=True,
        labelleft=True,
        labelsize=EXPLORATION_FONT_PT,
        pad=1.5,
    )
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title("Tahoe lung expression by mutation context", pad=4, fontsize=EXPLORATION_FONT_PT)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(True)
    ax.spines["left"].set_visible(True)
    ax.legend(
        frameon=False,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        markerscale=4.0,
        fontsize=EXPLORATION_FONT_PT,
        title="Mutation context",
        title_fontsize=EXPLORATION_FONT_PT,
        handlelength=1.2,
        handletextpad=0.5,
        borderaxespad=0.4,
    )
    fig.subplots_adjust(left=0.10, right=0.78, bottom=0.12, top=0.92)
    return fig


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    print("loading Tahoe...", flush=True)
    th_full = sc.read_h5ad(args.tahoe)
    print("computing Tahoe UMAP...", flush=True)
    th = compute_umap(th_full, max_cells=None)
    line_mut = load_line_mutations(th)

    figures = [
        (build_tahoe_mutation_context_umap(th, line_mut), args.stem_tahoe_mutation),
    ]
    if args.include_supporting:
        print("loading sci-Plex...", flush=True)
        sp_full = sc.read_h5ad(args.sciplex)
        print("computing sci-Plex UMAP...", flush=True)
        sp = compute_umap(sp_full, max_cells=args.sciplex_subsample)
        del sp_full
        figures = [
            (build_sciplex_moa_umap(sp), args.stem_sciplex),
            (build_tahoe_moa_umap(th), args.stem_tahoe),
            *figures,
        ]
    for fig, stem in figures:
        paths = save_cell_figure(fig, stem, outdir=args.outdir)
        plt.close(fig)
        for path in paths:
            print(f"wrote {path}")


if __name__ == "__main__":
    main()
