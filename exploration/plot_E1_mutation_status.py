#!/usr/bin/env python3
"""Figure E1 — cell-line driver-mutation status (Tahoe-15).

Builds an oncoprint-style matrix from `tahoe_lung_full.h5ad` `obsm['mutation_features']`
as a binary mutated/wild-type heatmap. Rows are hierarchically ordered by mutation
status; genes are ordered by mutation status with a pathway-membership penalty and
colored by shared pathway.
"""

from __future__ import annotations

import argparse
import pathlib

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist, squareform

from madrix.scripts.common.cell_figure_style import (
    EXPLORATION_FONT_PT,
    OKABE_ITO,
    nature_figsize,
    save_cell_figure,
    set_cell_style,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_DATA = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUTDIR = ROOT / "datasets" / "exploration" / "primary"

WILD_TYPE_COLOR = "#EEEEEE"

CATEGORIES = {
    "RTK/RAS/MAPK": ["KRAS", "EGFR", "NF1", "MET", "BRAF", "ALK", "ROS1", "RET", "ERBB2", "FGFR1", "FGFR3"],
    "PI3K/PTEN": ["PIK3CA", "PTEN"],
    "Cell cycle/TSG": ["TP53", "CDKN2A", "CDKN2B", "RB1", "MYC", "CCND1"],
    "Chromatin": ["SMARCA4", "ARID1A"],
    "Oxidative/LKB1": ["STK11", "KEAP1", "NFE2L2"],
    "Other": ["NOTCH1", "FAT1", "MDM2", "SOX2", "TERT", "ATM"],
}

CAT_COLORS = {
    "RTK/RAS/MAPK": OKABE_ITO["vermillion"],
    "PI3K/PTEN": OKABE_ITO["reddish_purple"],
    "Cell cycle/TSG": OKABE_ITO["green"],
    "Chromatin": OKABE_ITO["orange"],
    "Oxidative/LKB1": OKABE_ITO["yellow"],
    "Other": "#777777",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot E1 mutation oncoprint.")
    p.add_argument("--data", type=pathlib.Path, default=DEFAULT_DATA)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="fig_E1_mutation_oncoprint")
    return p.parse_args()


def load_line_mutations(path: pathlib.Path) -> pd.DataFrame:
    adata = sc.read_h5ad(path, backed="r")
    names = list(adata.uns["mutation_feature_names"])
    mut = pd.DataFrame(adata.obsm["mutation_features"], columns=names)
    mut["cell_name"] = adata.obs["cell_name"].values
    line_mut = mut.drop_duplicates("cell_name").set_index("cell_name")
    return line_mut


def gene_category(gene: str) -> str:
    for cat, genes in CATEGORIES.items():
        if gene in genes:
            return cat
    return "Other"


def hierarchical_order(values: pd.DataFrame) -> list[str]:
    """Return row labels ordered by average-linkage clustering on binary mutation status."""
    if values.shape[0] <= 2:
        return list(values.index)
    distances = pdist(values.to_numpy(dtype=float), metric="hamming")
    if np.allclose(distances, 0):
        return list(values.index)
    return values.index[leaves_list(linkage(distances, method="average"))].tolist()


def hierarchical_gene_order(values: pd.DataFrame, pathway_weight: float = 1.25) -> list[str]:
    """Order genes by mutation similarity while keeping shared-pathway genes close."""
    genes = list(values.columns)
    if len(genes) <= 2:
        return genes
    mutation_dist = squareform(pdist(values.T.to_numpy(dtype=float), metric="hamming"))
    pathways = np.array([gene_category(gene) for gene in genes])
    pathway_dist = (pathways[:, None] != pathways[None, :]).astype(float)
    distances = mutation_dist + pathway_weight * pathway_dist
    if np.allclose(distances, 0):
        return genes
    order = leaves_list(linkage(squareform(distances, checks=False), method="average"))
    return [genes[i] for i in order]


def build_figure(line_mut: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=EXPLORATION_FONT_PT)

    # Keep only variable genes (mutated in >=1 line)
    freq = line_mut.sum(axis=0)
    genes = freq[freq > 0].sort_values(ascending=False).index.tolist()
    mat = line_mut[genes].astype(int)
    mat = mat.loc[hierarchical_order(mat)]
    mat = mat[hierarchical_gene_order(mat)]

    n_lines, n_genes = mat.shape
    # Nature double-column (full page) width; slightly shorter than before for composite layout.
    fig, ax = plt.subplots(figsize=nature_figsize("double", height_mm=78))

    for i, line in enumerate(mat.index):
        for j, gene in enumerate(mat.columns):
            color = CAT_COLORS[gene_category(gene)] if mat.loc[line, gene] else WILD_TYPE_COLOR
            ax.add_patch(plt.Rectangle((j, i), 1, 1, color=color, ec="white", lw=0.45))

    ax.set_xlim(0, n_genes)
    ax.set_ylim(n_lines, 0)
    ax.set_xticks(np.arange(n_genes) + 0.5)
    ax.set_xticklabels(mat.columns, rotation=90, fontsize=EXPLORATION_FONT_PT)
    ax.set_yticks(np.arange(n_lines) + 0.5)
    ax.set_yticklabels(mat.index, fontsize=EXPLORATION_FONT_PT)
    ax.tick_params(left=False, bottom=False)
    ax.set_xlabel("Driver gene")
    ax.set_ylabel("Cell line")
    ax.set_title("Tahoe-15 driver-gene mutation status", fontsize=EXPLORATION_FONT_PT, pad=4)
    for spine in ax.spines.values():
        spine.set_visible(False)

    present_cats = [cat for cat in CATEGORIES if any(gene_category(gene) == cat for gene in mat.columns)]
    handles = [
        *(mpatches.Patch(facecolor=CAT_COLORS[cat], edgecolor="none", label=cat) for cat in present_cats),
        mpatches.Patch(facecolor=WILD_TYPE_COLOR, edgecolor="none", label="Wild type"),
    ]
    ax.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=EXPLORATION_FONT_PT)
    fig.subplots_adjust(left=0.16, right=0.80, bottom=0.22, top=0.90)
    return fig


def main() -> None:
    args = parse_args()
    line_mut = load_line_mutations(args.data)
    fig = build_figure(line_mut)
    paths = save_cell_figure(fig, args.stem, outdir=args.outdir)
    plt.close(fig)
    for path in paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
