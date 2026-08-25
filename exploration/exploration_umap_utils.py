"""Shared UMAP helpers for exploration figures (E3)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import patheffects as pe
from matplotlib.axes import Axes

from madrix.scripts.common.cell_figure_style import OKABE_ITO

# Separable Okabe–Ito mutation palette (E3b/E3c shared; color-blind safe)
MUTATION_CONTEXT_COLORS = {
    "KRAS/STK11/TP53": OKABE_ITO["vermillion"],
    "KRAS/STK11": OKABE_ITO["blue"],
    "KRAS/TP53": OKABE_ITO["reddish_purple"],
    "KRAS other": OKABE_ITO["green"],
    "KRAS WT": "#9E9E9E",
}


def shared_gene_column_map(
    sp_var: pd.DataFrame,
    th_var: pd.DataFrame,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Map sci-Plex and Tahoe matrix columns to a shared gene panel.

    sci-Plex ``var`` is indexed by ``gene_symbol``; Tahoe by ``ensembl_id``.
    Match primarily on uppercase gene symbol, with ensembl_id fallback.
    Returns ``(sp_col_idx, th_col_idx, labels)`` for slicing response vectors.
    """
    th_sym = th_var["gene_symbol"].astype(str).str.upper()
    th_ens = (
        th_var["ensembl_id"].astype(str)
        if "ensembl_id" in th_var.columns
        else pd.Series([""] * len(th_var), index=th_var.index)
    )
    sym_to_th: dict[str, int] = {}
    ens_to_th: dict[str, int] = {}
    for i, (sym, ens) in enumerate(zip(th_sym, th_ens)):
        if sym and sym != "NAN" and sym not in sym_to_th:
            sym_to_th[sym] = i
        if ens.startswith("ENSG") and ens not in ens_to_th:
            ens_to_th[ens] = i

    sp_pairs: list[tuple[int, int, str]] = []
    used_th: set[int] = set()
    for sp_i in range(len(sp_var)):
        row = sp_var.iloc[sp_i]
        sp_sym = str(sp_var.index[sp_i]).upper()
        sp_ens = str(row.get("ensembl_id", ""))
        th_i: int | None = None
        label = sp_sym
        if sp_sym in sym_to_th:
            th_i = sym_to_th[sp_sym]
        elif sp_ens.startswith("ENSG") and sp_ens in ens_to_th:
            th_i = ens_to_th[sp_ens]
            label = sp_ens
        if th_i is not None and th_i not in used_th:
            used_th.add(th_i)
            sp_pairs.append((sp_i, th_i, label))

    sp_idx = np.array([p[0] for p in sp_pairs], dtype=int)
    th_idx = np.array([p[1] for p in sp_pairs], dtype=int)
    labels = [p[2] for p in sp_pairs]
    return sp_idx, th_idx, labels


def compact_line_umap_coords(
    coords: np.ndarray,
    groups: np.ndarray,
    *,
    inner_scale: float = 0.3,
    outer_scale: float = 0.55,
) -> np.ndarray:
    """Pack per-group UMAP islands closer while preserving local structure within each group."""
    coords = np.asarray(coords, dtype=float)
    groups = np.asarray(groups)
    out = coords.copy()
    uniq = pd.unique(groups)
    cents = []
    for g in uniq:
        mask = groups == g
        cents.append(coords[mask].mean(axis=0))
    cents = np.asarray(cents, dtype=float)
    global_center = cents.mean(axis=0)
    cents_tight = global_center + outer_scale * (cents - global_center)
    for i, g in enumerate(uniq):
        mask = groups == g
        local = coords[mask] - coords[mask].mean(axis=0)
        out[mask] = cents_tight[i] + inner_scale * local
    return out


def layout_umap_from_line_means(
    vectors: np.ndarray,
    groups: np.ndarray,
    *,
    top_k_genes: int | None = 1500,
    n_pcs: int = 20,
    n_neighbors: int = 12,
    min_dist: float = 0.05,
    spread: float = 0.35,
    local_scale: float = 0.12,
    local_pcs: int = 6,
    seed: int = 0,
) -> np.ndarray:
    """Fit UMAP on per-group mean vectors; place rows with small PCA-local jitter."""
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler

    vectors = np.asarray(vectors, dtype=np.float32)
    groups = np.asarray(groups)
    if top_k_genes is not None:
        gene_mask = gene_mask_by_response_variance(vectors, top_k_genes)
        X = vectors[:, gene_mask]
    else:
        X = vectors

    uniq = pd.unique(groups)
    line_means = np.vstack([X[groups == g].mean(axis=0) for g in uniq])
    n_lines = len(uniq)
    line_umap = run_umap(
        line_means,
        n_pcs=min(n_pcs, n_lines - 2),
        n_neighbors=min(n_neighbors, n_lines - 1),
        min_dist=min_dist,
        spread=spread,
        seed=seed,
    )

    scaler = StandardScaler(with_mean=True, with_std=True)
    Xs = scaler.fit_transform(X.astype(np.float64))
    Xs = np.clip(Xs, -10, 10)
    n_comp = max(2, min(int(local_pcs), Xs.shape[0] - 2, Xs.shape[1] - 1))
    pca = PCA(n_components=n_comp, random_state=seed)
    pcs = pca.fit_transform(Xs)

    umap_span = max(float(np.ptp(line_umap[:, 0])), float(np.ptp(line_umap[:, 1])), 1e-6)
    jitter_scale = local_scale * umap_span

    out = np.zeros((len(vectors), 2), dtype=float)
    for i, g in enumerate(uniq):
        mask = groups == g
        anchor = line_umap[i]
        local = pcs[mask] - pcs[mask].mean(axis=0)
        out[mask] = anchor + local[:, :2] * jitter_scale
    return out


def gene_mask_by_response_variance(vectors: np.ndarray, top_k: int) -> np.ndarray:
    """Return boolean mask selecting the top_k highest-variance genes across rows."""
    if vectors.ndim != 2:
        raise ValueError("vectors must be 2D (n_conditions × n_genes)")
    n_genes = vectors.shape[1]
    k = min(int(top_k), n_genes)
    if k >= n_genes:
        return np.ones(n_genes, dtype=bool)
    var = np.nanvar(vectors.astype(np.float64), axis=0)
    order = np.argsort(var)[::-1]
    mask = np.zeros(n_genes, dtype=bool)
    mask[order[:k]] = True
    return mask


def run_umap(
    X: np.ndarray,
    *,
    n_pcs: int = 50,
    n_neighbors: int = 15,
    min_dist: float = 0.5,
    spread: float = 1.0,
    seed: int = 0,
    scale: bool = True,
    max_value: float = 10.0,
) -> np.ndarray:
    """Scale → PCA → neighbors → UMAP with explicit parameters. Returns (n, 2) coords."""
    adata = sc.AnnData(np.asarray(X, dtype=np.float32))
    if scale:
        sc.pp.scale(adata, max_value=max_value)
    n_comps = max(2, min(int(n_pcs), adata.n_obs - 2, adata.n_vars - 1))
    sc.tl.pca(adata, n_comps=n_comps, svd_solver="arpack")
    nn = max(2, min(int(n_neighbors), adata.n_obs - 1))
    sc.pp.neighbors(adata, n_neighbors=nn, n_pcs=n_comps)
    sc.tl.umap(adata, min_dist=float(min_dist), spread=float(spread), random_state=seed)
    return np.asarray(adata.obsm["X_umap"], dtype=float)


def run_umap_fit_project(
    X_fit: np.ndarray,
    X_project: np.ndarray | None = None,
    *,
    n_pcs: int = 50,
    n_neighbors: int = 15,
    min_dist: float = 0.5,
    spread: float = 1.0,
    seed: int = 0,
    scale: bool = True,
    max_value: float = 10.0,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Fit UMAP on X_fit; optionally project X_project into the same PCA+UMAP space.

    Projection uses PCA transform of the fit model, then nearest-neighbor
    interpolation in UMAP space (mean of k nearest fit points in PCA space).
    """
    from sklearn.decomposition import PCA
    from sklearn.neighbors import NearestNeighbors
    from sklearn.preprocessing import StandardScaler

    X_fit = np.asarray(X_fit, dtype=np.float64)
    scaler = StandardScaler(with_mean=True, with_std=True)
    X_fit_s = scaler.fit_transform(X_fit)
    if scale:
        X_fit_s = np.clip(X_fit_s, -max_value, max_value)

    n_comps = max(2, min(int(n_pcs), X_fit.shape[0] - 2, X_fit.shape[1] - 1))
    pca = PCA(n_components=n_comps, random_state=seed)
    pcs_fit = pca.fit_transform(X_fit_s)

    # Build AnnData from PCA for neighbors/UMAP
    adata = sc.AnnData(pcs_fit.astype(np.float32))
    adata.obsm["X_pca"] = pcs_fit.astype(np.float32)
    nn = max(2, min(int(n_neighbors), adata.n_obs - 1))
    sc.pp.neighbors(adata, n_neighbors=nn, n_pcs=n_comps, use_rep="X_pca")
    sc.tl.umap(adata, min_dist=float(min_dist), spread=float(spread), random_state=seed)
    umap_fit = np.asarray(adata.obsm["X_umap"], dtype=float)

    if X_project is None or len(X_project) == 0:
        return umap_fit, None

    X_proj = np.asarray(X_project, dtype=np.float64)
    X_proj_s = scaler.transform(X_proj)
    if scale:
        X_proj_s = np.clip(X_proj_s, -max_value, max_value)
    pcs_proj = pca.transform(X_proj_s)

    k = min(5, len(pcs_fit))
    nbrs = NearestNeighbors(n_neighbors=k).fit(pcs_fit)
    _, idx = nbrs.kneighbors(pcs_proj)
    umap_proj = umap_fit[idx].mean(axis=1)
    return umap_fit, umap_proj


def label_centroids(
    ax: Axes,
    coords: np.ndarray,
    labels: list[str] | np.ndarray,
    *,
    groups: np.ndarray | None = None,
    fontsize: float = 5.2,
    offset_scale: float = 0.08,
    leader: bool = True,
    mark_centroid: bool = True,
    halo: bool = True,
    max_offset_scale: float | None = None,
    fontweight: str = "bold",
    max_iter: int = 40,
) -> None:
    """Place labels near group centroids with simple repulsion and optional leader lines.

    If ``groups`` is None, each row of ``coords`` is treated as its own point and
    ``labels`` must align 1:1. If ``groups`` is provided, centroids are computed
    per unique group and ``labels`` must align with unique group order (sorted).
    Set ``mark_centroid=False`` to omit the black centroid markers.
    Set ``halo=False`` to draw plain text without a white stroke background.
    ``max_offset_scale`` (in units of the centroid span) clamps how far a label
    may drift from its own centroid after repulsion.
    """
    coords = np.asarray(coords, dtype=float)
    if groups is not None:
        groups = np.asarray(groups)
        uniq = sorted(pd.unique(groups))
        if len(labels) != len(uniq):
            raise ValueError(
                f"labels length ({len(labels)}) must match unique groups ({len(uniq)})"
            )
        cents = []
        labs = []
        for g, lab in zip(uniq, labels):
            mask = groups == g
            if not np.any(mask):
                continue
            cents.append(coords[mask].mean(axis=0))
            labs.append(str(lab))
        cents = np.asarray(cents, dtype=float)
    else:
        cents = coords.copy()
        labs = [str(x) for x in labels]

    if len(cents) == 0:
        return

    # Normalize span for offset units
    span = max(float(np.ptp(cents[:, 0])), float(np.ptp(cents[:, 1])), 1e-6)
    step = offset_scale * span
    positions = cents.copy()

    # Radial push from global center + pairwise repulsion
    center = cents.mean(axis=0)
    for i in range(len(positions)):
        d = positions[i] - center
        n = np.linalg.norm(d)
        if n < 1e-9:
            d = np.array([1.0, 0.0])
            n = 1.0
        positions[i] = cents[i] + (d / n) * step * 1.2

    for _ in range(max_iter):
        moved = False
        for i in range(len(positions)):
            for j in range(i + 1, len(positions)):
                delta = positions[i] - positions[j]
                dist = np.linalg.norm(delta)
                min_d = step * 1.6
                if dist < min_d and dist > 1e-9:
                    push = (min_d - dist) / 2 * (delta / dist)
                    positions[i] += push
                    positions[j] -= push
                    moved = True
                elif dist <= 1e-9:
                    positions[i] += np.array([step * 0.3, step * 0.2])
                    moved = True
        if not moved:
            break

    # Keep labels anchored near their own cluster (fixes far-drifted labels like NCI-H661).
    max_offset = (max_offset_scale if max_offset_scale is not None else offset_scale * 2.0) * span
    for i in range(len(positions)):
        delta = positions[i] - cents[i]
        dist = float(np.linalg.norm(delta))
        if dist > max_offset and dist > 1e-9:
            positions[i] = cents[i] + delta * (max_offset / dist)

    stroke = [pe.withStroke(linewidth=2.0, foreground="white")] if halo else None
    for (cx, cy), (px, py), lab in zip(cents, positions, labs):
        if leader and (abs(px - cx) + abs(py - cy)) > step * 0.3:
            ax.plot([cx, px], [cy, py], color="#555555", lw=0.4, zorder=4, solid_capstyle="round")
        if mark_centroid:
            ax.scatter([cx], [cy], s=12, color="black", zorder=5, linewidth=0)
        text_kwargs = dict(
            ha="center",
            va="center",
            fontsize=fontsize,
            fontweight=fontweight,
            color="black",
            zorder=6,
        )
        if stroke is not None:
            text_kwargs["path_effects"] = stroke
        ax.text(px, py, lab, **text_kwargs)


def compute_expression_umap(
    adata: sc.AnnData,
    *,
    max_cells: int | None = None,
    seed: int = 0,
    n_pcs: int = 50,
    n_neighbors: int = 15,
    min_dist: float = 0.5,
    spread: float = 1.0,
) -> sc.AnnData:
    """Normalize → log1p → scale → PCA → neighbors → UMAP on an AnnData copy."""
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
    n_comps = max(2, min(int(n_pcs), adata.n_obs - 2, adata.n_vars - 1))
    sc.tl.pca(adata, n_comps=n_comps, svd_solver="arpack")
    nn = max(2, min(int(n_neighbors), adata.n_obs - 1))
    sc.pp.neighbors(adata, n_neighbors=nn, n_pcs=n_comps)
    sc.tl.umap(adata, min_dist=float(min_dist), spread=float(spread), random_state=seed)
    return adata


def layout_expression_umap_from_line_means(
    adata: sc.AnnData,
    group_col: str,
    *,
    top_k_genes: int = 2000,
    n_pcs: int = 20,
    n_neighbors: int = 12,
    min_dist: float = 0.05,
    spread: float = 0.35,
    local_scale: float = 0.08,
    local_pcs: int = 8,
    seed: int = 0,
) -> sc.AnnData:
    """Normalize → log1p → scale, then compact line-anchor UMAP layout."""
    adata = adata.copy()
    adata.X = adata.layers["counts"].copy() if "counts" in adata.layers else adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.scale(adata, max_value=10)
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    groups = adata.obs[group_col].astype(str).to_numpy()
    adata.obsm["X_umap"] = layout_umap_from_line_means(
        X.astype(np.float32),
        groups,
        top_k_genes=top_k_genes,
        n_pcs=n_pcs,
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        spread=spread,
        local_scale=local_scale,
        local_pcs=local_pcs,
        seed=seed,
    )
    return adata
