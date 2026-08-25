"""Shared R² helpers for sci-Plex / Tahoe condition-level evaluation.

Primary change metric: **log₂ fold-change** vs matched vehicle control
``log2((μ_pert + ε) / (μ_ctrl + ε))`` on count-scale means.

Δlog1p is retained only as an optional legacy diagnostic (not headline).
"""

from __future__ import annotations

import os

import numpy as np
from sklearn.metrics import r2_score

LOG2FC_EPS = 0.01  # count-scale pseudocount (~1 UMI / 100 cells); was 1e-8 (artifact-prone)


def resolved_log2fc_eps() -> float:
    """Active pseudocount: ``MADRIX_LOG2FC_EPS`` env override, else ``LOG2FC_EPS``."""
    raw = os.environ.get("MADRIX_LOG2FC_EPS")
    if raw is not None and str(raw).strip():
        return float(raw)
    return LOG2FC_EPS


def safe_r2(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    y_true = np.asarray(y_true, dtype=float).ravel()
    y_pred = np.asarray(y_pred, dtype=float).ravel()
    if y_true.size < 2 or not np.isfinite(y_true).all() or not np.isfinite(y_pred).all():
        return float("nan")
    if np.allclose(y_true, y_true[0]):
        return float("nan")
    return float(r2_score(y_true, y_pred))


def _mean_log1p_to_counts(mean_log1p: np.ndarray) -> np.ndarray:
    """Invert log1p of per-cell counts averaged in log1p space → approximate count-scale mean."""
    return np.expm1(np.clip(mean_log1p, a_min=None, a_max=20.0))


def log2_fold_change_counts(
    pert_counts: np.ndarray, ctrl_counts: np.ndarray, eps: float | None = None
) -> np.ndarray:
    """log2FC directly on count-scale means."""
    eps = resolved_log2fc_eps() if eps is None else eps
    mp = np.asarray(pert_counts, dtype=float)
    mc = np.asarray(ctrl_counts, dtype=float)
    return np.log2((mp + eps) / (mc + eps))


def log2_fold_change(
    pert_mean_log1p: np.ndarray, ctrl_mean_log1p: np.ndarray, eps: float | None = None
) -> np.ndarray:
    """log2FC on count-scale means reconstructed from log1p condition means."""
    eps = resolved_log2fc_eps() if eps is None else eps
    mp = _mean_log1p_to_counts(pert_mean_log1p)
    mc = _mean_log1p_to_counts(ctrl_mean_log1p)
    return log2_fold_change_counts(mp, mc, eps=eps)


def condition_r2(
    true_log1p: np.ndarray,
    pred_log1p: np.ndarray,
    ctrl_log1p: np.ndarray,
    gene_idx: np.ndarray | slice | None = None,
    *,
    include_delta_log1p: bool = True,
    eps: float | None = None,
) -> dict[str, float]:
    """R² on post-treatment mean and log₂FC for selected genes (None = all).

    Control means use the observed control profile for both true and predicted log2FC.
    """
    eps = resolved_log2fc_eps() if eps is None else eps
    if gene_idx is None:
        xt, xp, xc = true_log1p, pred_log1p, ctrl_log1p
    else:
        xt = true_log1p[:, gene_idx]
        xp = pred_log1p[:, gene_idx]
        xc = ctrl_log1p[:, gene_idx]
    true_mean = xt.mean(0)
    pred_mean = xp.mean(0)
    ctrl_mean = xc.mean(0)
    true_log2fc = log2_fold_change(true_mean, ctrl_mean, eps=eps)
    pred_log2fc = log2_fold_change(pred_mean, ctrl_mean, eps=eps)
    out = {
        "r2_mean": safe_r2(true_mean, pred_mean),
        "r2_log2fc": safe_r2(true_log2fc, pred_log2fc),
        "r2_var": safe_r2(xt.var(0), xp.var(0)),
        "log2fc_eps": eps,
    }
    if include_delta_log1p:
        out["r2_delta_log1p"] = safe_r2(true_mean - ctrl_mean, pred_mean - ctrl_mean)
    return out


def condition_r2_all_and_deg(
    true_log1p: np.ndarray,
    pred_log1p: np.ndarray,
    ctrl_log1p: np.ndarray,
    deg_idx: np.ndarray,
    *,
    include_delta_log1p: bool = True,
    eps: float | None = None,
) -> dict[str, float]:
    """All-gene then DEG R² (mean, log2FC, var; optional Δlog1p legacy)."""
    eps = resolved_log2fc_eps() if eps is None else eps
    all_m = condition_r2(
        true_log1p,
        pred_log1p,
        ctrl_log1p,
        gene_idx=None,
        include_delta_log1p=include_delta_log1p,
        eps=eps,
    )
    deg_m = condition_r2(
        true_log1p,
        pred_log1p,
        ctrl_log1p,
        gene_idx=deg_idx,
        include_delta_log1p=include_delta_log1p,
        eps=eps,
    )
    out = {
        "r2_mean_all": all_m["r2_mean"],
        "r2_mean_log2fc_all": all_m["r2_log2fc"],
        "r2_var_all": all_m["r2_var"],
        "r2_mean_deg": deg_m["r2_mean"],
        "r2_mean_log2fc_deg": deg_m["r2_log2fc"],
        "r2_var_deg": deg_m["r2_var"],
        "log2fc_eps": eps,
        # Figure/legacy aliases: "lfc" now means log2FC (Methods-aligned), not Δlog1p
        "r2_mean_lfc_all": all_m["r2_log2fc"],
        "r2_mean_lfc_deg": deg_m["r2_log2fc"],
        "r2_lfc_all": all_m["r2_log2fc"],
        "r2_lfc": deg_m["r2_log2fc"],
    }
    if include_delta_log1p:
        out["r2_delta_log1p_all"] = all_m["r2_delta_log1p"]
        out["r2_delta_log1p_deg"] = deg_m["r2_delta_log1p"]
    return out
