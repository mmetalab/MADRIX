#!/usr/bin/env python3
"""Figure E3 — cells & gene expression visualization.

Cell-count panels + expression UMAPs:
- sci-Plex 3 A549 by MOA / by dose
- Tahoe-15 by cell line (with mutation status) / by genotype cluster

Subsamples sci-Plex to 45k cells for UMAP speed; Tahoe full (40,707).
"""

from __future__ import annotations

import argparse
import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.cluster import KMeans

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_SCIPLEX = ROOT / "datasets" / "sciplex3_a549_cpa.h5ad"
DEFAULT_TAHOE = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUTDIR = ROOT / "datasets" / "exploration"

DOSE_CMAP = "viridis"
LINE_CMAP = plt.get_cmap("tab20")
CLUSTER_COLORS = [OKABE_ITO["blue"], OKABE_ITO["orange"], OKABE_ITO["green"], OKABE_ITO["reddish_purple"], OKABE_ITO["sky_blue"]]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot E3 cells and expression UMAPs.")
    p.add_argument("--sciplex", type=pathlib.Path, default=DEFAULT_SCIPLEX)
    p.add_argument("--tahoe", type=pathlib.Path, default=DEFAULT_TAHOE)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="fig_E3_expression_umap")
    p.add_argument("--sciplex-subsample", type=int, default=45000)
    p.add_argument("--n-clusters", type=int, default=5)
    return p.parse_args()


def compute_umap(adata: sc.AnnData, max_cells: int | None = None, seed: int = 0) -> sc.AnnData:
    if max_cells is not None and adata.n_obs > max_cells:
        rng = np.random.default_rng(seed)
        keep = rng.choice(adata.n_obs, size=max_cells, replace=False)
        adata = adata[keep].copy()
    else:
        adata = adata.copy()
    adata.X = adata.layers["counts"].copy() if "counts" in adata.layers else adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50, svd_solver="lbfgs")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=50)
    sc.tl.umap(adata, random_state=seed)
    return adata


def plot_cell_counts(ax, sp: sc.AnnData, th: sc.AnnData) -> None:
    sp_counts = sp.obs["pathway_level_1"].value_counts().head(10)
    th_counts = th.obs["cell_name"].value_counts()
    y = np.arange(len(sp_counts) + len(th_counts))
    sp_y = y[: len(sp_counts)]
    th_y = y[len(sp_counts):]
    ax.barh(sp_y, sp_counts.values, color=OKABE_ITO["sky_blue"], height=0.7, label="sci-Plex 3 (by MOA, top 10)")
    ax.barh(th_y, th_counts.values, color=OKABE_ITO["green"], height=0.7, label="Tahoe-100M (by cell line)")
    ax.set_yticks(y)
    ax.set_yticklabels(list(sp_counts.index) + list(th_counts.index), fontsize=5.5)
    ax.invert_yaxis()
    ax.set_xlabel("# cells")
    ax.set_title("Cell counts by category", fontsize=7)
    ax.legend(frameon=False, fontsize=5.5, loc="lower right")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def plot_sciplex_moa(ax, sp: sc.AnnData) -> None:
    moa = sp.obs["pathway_level_1"].astype(str)
    cats = moa.value_counts().index.tolist()
    palette = plt.get_cmap("tab10")
    for i, cat in enumerate(cats):
        mask = moa == cat
        ax.scatter(
            sp.obsm["X_umap"][mask, 0],
            sp.obsm["X_umap"][mask, 1],
            s=2, color=palette(i % 10), alpha=0.55, linewidth=0, label=cat,
        )
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title("sci-Plex 3 A549 — by MOA", fontsize=7)
    ax.legend(frameon=False, fontsize=5, loc="best", markerscale=2)


def plot_sciplex_dose(ax, sp: sc.AnnData) -> None:
    dose = sp.obs["dose_value"].astype(float)
    log_dose = np.log10(dose + 1)
    sc = ax.scatter(
        sp.obsm["X_umap"][:, 0], sp.obsm["X_umap"][:, 1],
        c=log_dose, cmap=DOSE_CMAP, s=2, alpha=0.6, linewidth=0,
    )
    cb = ax.figure.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("log10(dose nM + 1)", fontsize=5.5)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title("sci-Plex 3 A549 — by dose", fontsize=7)


def plot_tahoe_lines(ax, th: sc.AnnData, line_mut: pd.DataFrame) -> None:
    lines = th.obs["cell_name"].astype(str)
    cats = lines.value_counts().index.tolist()
    palette = plt.get_cmap("tab20")
    for i, line in enumerate(cats):
        mask = lines == line
        ax.scatter(
            th.obsm["X_umap"][mask, 0], th.obsm["X_umap"][mask, 1],
            s=3, color=palette(i % 20), alpha=0.6, linewidth=0,
        )
        coords = th.obsm["X_umap"][mask]
        ax.text(coords[:, 0].mean(), coords[:, 1].mean(), str(i + 1), fontsize=6, ha="center", va="center", fontweight="bold")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title("Tahoe lung — by cell line (numbered)", fontsize=7)
    legend_lines = []
    for i, line in enumerate(cats):
        muts = line_mut.loc[line]
        drivers = muts[muts > 0].index.tolist()
        legend_lines.append(f"{i + 1} {line}: {', '.join(drivers) if drivers else 'WT'}")
    ax.text(
        1.02, 0.5, "\n".join(legend_lines),
        transform=ax.transAxes, fontsize=5, va="center", ha="left",
        family="monospace",
    )


def plot_tahoe_clusters(ax, th: sc.AnnData, line_mut: pd.DataFrame, n_clusters: int) -> None:
    km = KMeans(n_clusters=n_clusters, n_init=10, random_state=0)
    line_clusters = km.fit_predict(line_mut.values)
    cluster_map = dict(zip(line_mut.index, line_clusters))
    cell_cluster = th.obs["cell_name"].map(cluster_map).astype(int).values
    for c in range(n_clusters):
        mask = cell_cluster == c
        ax.scatter(
            th.obsm["X_umap"][mask, 0], th.obsm["X_umap"][mask, 1],
            s=3, color=CLUSTER_COLORS[c], alpha=0.6, linewidth=0, label=f"c{c}",
        )
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title("Tahoe lung — by genotype cluster", fontsize=7)
    ax.legend(frameon=False, fontsize=5.5, loc="best", markerscale=2)


def load_line_mutations(adata: sc.AnnData) -> pd.DataFrame:
    names = list(adata.uns["mutation_feature_names"])
    mut = pd.DataFrame(adata.obsm["mutation_features"], columns=names)
    mut["cell_name"] = adata.obs["cell_name"].values
    return mut.drop_duplicates("cell_name").set_index("cell_name")


def build_figure(sp: sc.AnnData, th: sc.AnnData, line_mut: pd.DataFrame, n_clusters: int) -> plt.Figure:
    set_cell_style()
    fig = plt.figure(figsize=cell_figsize("full", height_mm=190))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.1, 1.1], hspace=0.5, wspace=0.3)
    ax_counts = fig.add_subplot(gs[0, :])
    ax_a = fig.add_subplot(gs[1, 0])
    ax_b = fig.add_subplot(gs[1, 1])
    ax_c = fig.add_subplot(gs[2, 0])
    ax_d = fig.add_subplot(gs[2, 1])
    plot_cell_counts(ax_counts, sp, th)
    plot_sciplex_moa(ax_a, sp)
    plot_sciplex_dose(ax_b, sp)
    plot_tahoe_lines(ax_c, th, line_mut)
    plot_tahoe_clusters(ax_d, th, line_mut, n_clusters)
    for ax, label in zip([ax_counts, ax_a, ax_b, ax_c, ax_d], "ABCDE"):
        panel_label(ax, label)
    return fig


def main() -> None:
    args = parse_args()
    print("loading sci-Plex...", flush=True)
    sp_full = sc.read_h5ad(args.sciplex)
    print("computing sci-Plex UMAP...", flush=True)
    sp = compute_umap(sp_full, max_cells=args.sciplex_subsample)
    del sp_full
    print("loading Tahoe...", flush=True)
    th = sc.read_h5ad(args.tahoe)
    line_mut = load_line_mutations(th)
    print("computing Tahoe UMAP...", flush=True)
    th = compute_umap(th, max_cells=None)
    fig = build_figure(sp, th, line_mut, args.n_clusters)
    paths = save_cell_figure(fig, args.stem, outdir=args.outdir)
    plt.close(fig)
    for path in paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
