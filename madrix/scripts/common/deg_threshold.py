#!/usr/bin/env python3
"""Threshold DEG helper: t-test, padj<0.05, |log2FC|>0.5 (Methods-aligned)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc

PADJ_MAX = 0.05
ABS_LOG2FC_MIN = 0.5
MIN_DEG = 5
FALLBACK_TOPN = 20


def threshold_deg_names(
    adata,
    groupby: str,
    reference: str,
    group: str,
    *,
    padj_max: float = PADJ_MAX,
    abs_log2fc_min: float = ABS_LOG2FC_MIN,
    min_deg: int = MIN_DEG,
    fallback_topn: int = FALLBACK_TOPN,
) -> tuple[list[str], str]:
    """Return DEG gene names for one group vs reference.

    Expects ``adata`` already log-normalized for rank_genes_groups, with
    ``groupby`` categorical including ``reference`` and ``group``.
    """
    # Prefer precomputed results if present for this group
    if "rank_genes_groups" in adata.uns:
        names = adata.uns["rank_genes_groups"]["names"]
        if group in getattr(names, "dtype", type("x", (), {"names": []})).names if hasattr(names, "dtype") else []:
            pass

    sc.tl.rank_genes_groups(
        adata,
        groupby=groupby,
        reference=reference,
        groups=[group],
        method="t-test",
        n_genes=min(200, adata.n_vars),
        key_added="_madrix_deg",
    )
    res = sc.get.rank_genes_groups_df(adata, group=group, key="_madrix_deg")
    # Scanpy names: names, scores, pvals, pvals_adj, logfoldchanges
    lfc_col = "logfoldchanges" if "logfoldchanges" in res.columns else None
    padj_col = "pvals_adj" if "pvals_adj" in res.columns else "pvals"
    if lfc_col is None:
        ranked = res["names"].astype(str).tolist()[:fallback_topn]
        return ranked, "top20_fallback_no_lfc"

    keep = res[(res[padj_col] < padj_max) & (res[lfc_col].abs() > abs_log2fc_min)]
    names = keep["names"].astype(str).tolist()
    if len(names) < min_deg:
        ranked = res["names"].astype(str).tolist()[:fallback_topn]
        return ranked, "top20_fallback"
    return names, "threshold"


def threshold_deg_idx(
    adata,
    control_mask,
    pert_mask,
    *,
    groupby_key: str = "_madrix_deg_group",
) -> tuple[np.ndarray, str, int]:
    """Return gene indices for threshold DEGs between pert vs control cells.

    Temporarily writes a binary group column on ``adata.obs`` for Scanpy.
    """
    labels = np.array(["other"] * adata.n_obs, dtype=object)
    labels[np.asarray(control_mask)] = "control"
    labels[np.asarray(pert_mask)] = "pert"
    adata.obs[groupby_key] = pd.Categorical(labels)
    sub = adata[adata.obs[groupby_key].isin(["control", "pert"])].copy()
    # rank_genes_groups expects log-normalized X; use log1p counts layer if present
    if "counts" in sub.layers:
        sub.X = sub.layers["counts"].copy()
        sc.pp.normalize_total(sub, target_sum=1e4)
        sc.pp.log1p(sub)
    names, mode = threshold_deg_names(sub, groupby=groupby_key, reference="control", group="pert")
    idx = np.where(np.isin(adata.var_names.astype(str), names))[0]
    return idx, mode, int(len(names))
