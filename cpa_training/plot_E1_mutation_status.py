#!/usr/bin/env python3
"""Figure E1 — cell-line driver-mutation status (Tahoe-15 + sci-Plex A549 anchor).

Builds an oncoprint-style matrix from `tahoe_lung_full.h5ad` `obsm['mutation_features']`
with functional-category colors, genotype-cluster sidebar, marginal frequency/burden
bars, and A549 highlighted as the sci-Plex anchor.
"""

from __future__ import annotations

import argparse
import pathlib

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.cluster import KMeans

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_DATA = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUTDIR = ROOT / "datasets" / "exploration"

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
    "PI3K/PTEN": OKABE_ITO["blue"],
    "Cell cycle/TSG": OKABE_ITO["green"],
    "Chromatin": OKABE_ITO["reddish_purple"],
    "Oxidative/LKB1": OKABE_ITO["orange"],
    "Other": "#888888",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot E1 mutation oncoprint.")
    p.add_argument("--data", type=pathlib.Path, default=DEFAULT_DATA)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="fig_E1_mutation_oncoprint")
    p.add_argument("--n-clusters", type=int, default=5)
    return p.parse_args()


def gene_category(gene: str) -> str:
    for cat, genes in CATEGORIES.items():
        if gene in genes:
            return cat
    return "Other"


def load_line_mutations(path: pathlib.Path) -> pd.DataFrame:
    adata = sc.read_h5ad(path, backed="r")
    names = list(adata.uns["mutation_feature_names"])
    mut = pd.DataFrame(adata.obsm["mutation_features"], columns=names)
    mut["cell_name"] = adata.obs["cell_name"].values
    line_mut = mut.drop_duplicates("cell_name").set_index("cell_name")
    return line_mut


def build_figure(line_mut: pd.DataFrame, n_clusters: int) -> plt.Figure:
    set_cell_style()
    # Cluster lines by genotype
    km = KMeans(n_clusters=n_clusters, n_init=10, random_state=0)
    clusters = km.fit_predict(line_mut.values)
    line_mut = line_mut.copy()
    line_mut["cluster"] = [f"c{c}" for c in clusters]
    line_mut = line_mut.sort_values(["cluster", "cell_name"])
    cluster_labels = line_mut["cluster"].tolist()
    line_mut = line_mut.drop(columns=["cluster"])

    # Keep only variable genes (mutated in >=1 line)
    freq = line_mut.sum(axis=0)
    genes = freq[freq > 0].sort_values(ascending=False).index.tolist()
    mat = line_mut[genes]

    # Order genes by category then frequency
    genes_sorted = sorted(genes, key=lambda g: (gene_category(g), -freq[g]))
    mat = mat[genes_sorted]

    n_lines, n_genes = mat.shape
    fig = plt.figure(figsize=cell_figsize("full", height_mm=125))
    gs = fig.add_gridspec(
        2, 2,
        width_ratios=[n_genes, 2.2],
        height_ratios=[1.0, n_lines],
        wspace=0.08, hspace=0.06,
    )
    ax_freq = fig.add_subplot(gs[0, 0])
    ax_mat = fig.add_subplot(gs[1, 0])
    ax_burden = fig.add_subplot(gs[1, 1])
    ax_cluster = fig.add_subplot(gs[0, 1])

    # Main matrix
    for i, line in enumerate(mat.index):
        for j, gene in enumerate(mat.columns):
            if mat.iloc[i, j] > 0:
                ax_mat.add_patch(plt.Rectangle((j, n_lines - 1 - i), 1, 1, color=CAT_COLORS[gene_category(gene)], ec="white", lw=0.3))
            else:
                ax_mat.add_patch(plt.Rectangle((j, n_lines - 1 - i), 1, 1, color="#EEEEEE", ec="white", lw=0.3))
    ax_mat.set_xlim(0, n_genes)
    ax_mat.set_ylim(0, n_lines)
    ax_mat.set_xticks(np.arange(n_genes) + 0.5)
    ax_mat.set_xticklabels(mat.columns, rotation=90, fontsize=6)
    yticklabels = [f"{c} {ln}" for c, ln in zip(cluster_labels, mat.index)]
    ax_mat.set_yticks(np.arange(n_lines) + 0.5)
    ax_mat.set_yticklabels(yticklabels, fontsize=6)
    for i, label in enumerate(ax_mat.get_yticklabels()):
        if mat.index[i] == "A549":
            label.set_color(OKABE_ITO["vermillion"])
            label.set_fontweight("bold")
    ax_mat.set_xlabel("Driver gene")
    ax_mat.set_ylabel("Cell line (by genotype cluster)")
    for spine in ax_mat.spines.values():
        spine.set_visible(False)
    ax_mat.tick_params(left=False, bottom=False)

    # Top frequency bar
    ax_freq.bar(np.arange(n_genes) + 0.5, freq[genes_sorted].values, color=[CAT_COLORS[gene_category(g)] for g in genes_sorted], width=0.85)
    ax_freq.set_xlim(0, n_genes)
    ax_freq.set_ylim(0, freq.max() + 1)
    ax_freq.set_xticks([])
    ax_freq.set_ylabel("# lines")
    ax_freq.set_title("Tahoe-15 driver-mutation oncoprint (A549 = sci-Plex anchor)", fontsize=7, pad=4)
    for spine in ["top", "right"]:
        ax_freq.spines[spine].set_visible(False)

    # Right burden bar
    burden = mat.sum(axis=1).values
    ax_burden.barh(np.arange(n_lines) + 0.5, burden, color="#555555", height=0.8)
    ax_burden.set_ylim(0, n_lines)
    ax_burden.set_xlim(0, burden.max() + 1)
    ax_burden.set_yticks([])
    ax_burden.set_xlabel("# mut")
    for spine in ["top", "right", "left"]:
        ax_burden.spines[spine].set_visible(False)

    # Cluster sidebar
    unique_clusters = sorted(set(cluster_labels))
    cluster_colors = dict(zip(unique_clusters, [OKABE_ITO["blue"], OKABE_ITO["orange"], OKABE_ITO["green"], OKABE_ITO["reddish_purple"], OKABE_ITO["sky_blue"]]))
    for i, c in enumerate(cluster_labels):
        ax_cluster.add_patch(plt.Rectangle((0, n_lines - 1 - i), 1, 1, color=cluster_colors[c]))
    ax_cluster.set_xlim(0, 1)
    ax_cluster.set_ylim(0, n_lines)
    ax_cluster.set_xticks([])
    ax_cluster.set_yticks([])
    ax_cluster.set_title("cluster", fontsize=6)
    for spine in ax_cluster.spines.values():
        spine.set_visible(False)

    panel_label(ax_freq, "A", x=-0.06, y=1.08)
    return fig


def main() -> None:
    args = parse_args()
    line_mut = load_line_mutations(args.data)
    fig = build_figure(line_mut, args.n_clusters)
    paths = save_cell_figure(fig, args.stem, outdir=args.outdir)
    plt.close(fig)
    for path in paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
