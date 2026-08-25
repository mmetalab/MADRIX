"""Cache count-scale condition means for offline log2FC eps sweeps and rescoring."""

from __future__ import annotations

import hashlib
import pathlib
from typing import Any

import numpy as np
import pandas as pd

from madrix.scripts.common.eval_r2 import (
    _mean_log1p_to_counts,
    condition_r2_all_and_deg,
    log2_fold_change_counts,
    safe_r2,
)
from madrix.scripts.common.paths import CACHE

CACHE_DIR = CACHE / "log2fc_means"

ALLGENE_SUBSAMPLE_N = 200
DEG_GENES_STORED = 50


def cache_dir() -> pathlib.Path:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    return CACHE_DIR


def _stable_subsample(key: str, *, seed: int = 0, target_n: int = ALLGENE_SUBSAMPLE_N, expected_total: int = 500) -> bool:
    digest = hashlib.md5(f"{seed}:{key}".encode()).hexdigest()
    bucket = int(digest[:8], 16) / 0xFFFFFFFF
    return bucket < min(1.0, target_n / max(expected_total, 1))


class Log2fcMeansCache:
    """Collect per-condition count-scale means during a forward-pass scoring loop."""

    def __init__(
        self,
        protocol: str,
        *,
        subsample_n: int = ALLGENE_SUBSAMPLE_N,
        expected_total: int = 500,
        seed: int = 0,
    ):
        self.protocol = protocol
        self.subsample_n = subsample_n
        self.expected_total = expected_total
        self.seed = seed
        self.deg_rows: list[dict[str, Any]] = []
        self._allgene_meta: list[dict[str, Any]] = []
        self._allgene_true: list[np.ndarray] = []
        self._allgene_pred: list[np.ndarray] = []
        self._allgene_ctrl: list[np.ndarray] = []
        self._seen_keys: set[str] = set()

    def record(
        self,
        condition_key: str,
        *,
        split: str,
        gene_names: list[str] | np.ndarray,
        deg_names_top50: list[str],
        true_mean_log1p: np.ndarray,
        pred_mean_log1p: np.ndarray,
        ctrl_mean_log1p: np.ndarray,
        meta: dict[str, Any] | None = None,
    ) -> None:
        if condition_key in self._seen_keys:
            return
        self._seen_keys.add(condition_key)

        true_counts = _mean_log1p_to_counts(true_mean_log1p)
        pred_counts = _mean_log1p_to_counts(pred_mean_log1p)
        ctrl_counts = _mean_log1p_to_counts(ctrl_mean_log1p)
        gene_index = {g: i for i, g in enumerate(gene_names)}
        base = {"protocol": self.protocol, "condition_key": condition_key, "split": split}
        if meta:
            base.update(meta)

        for rank, gene in enumerate(deg_names_top50[:DEG_GENES_STORED]):
            idx = gene_index.get(gene)
            if idx is None:
                continue
            self.deg_rows.append(
                {
                    **base,
                    "gene": gene,
                    "gene_rank": int(rank),
                    "true_pert": float(true_counts[idx]),
                    "pred_pert": float(pred_counts[idx]),
                    "ctrl": float(ctrl_counts[idx]),
                }
            )

        if _stable_subsample(
            condition_key, seed=self.seed, target_n=self.subsample_n, expected_total=self.expected_total
        ):
            self._allgene_meta.append(base)
            self._allgene_true.append(true_counts.astype(np.float32))
            self._allgene_pred.append(pred_counts.astype(np.float32))
            self._allgene_ctrl.append(ctrl_counts.astype(np.float32))

    def write(self) -> tuple[pathlib.Path | None, pathlib.Path | None]:
        out_dir = cache_dir()
        deg_path = out_dir / f"{self.protocol}_deg_means.parquet"
        all_path = out_dir / f"{self.protocol}_allgene_means.npz"

        deg_written = None
        if self.deg_rows:
            pd.DataFrame(self.deg_rows).to_parquet(deg_path, index=False)
            deg_written = deg_path

        all_written = None
        if self._allgene_meta:
            np.savez_compressed(
                all_path,
                condition_keys=np.array([m["condition_key"] for m in self._allgene_meta], dtype=object),
                true=np.stack(self._allgene_true, axis=0),
                pred=np.stack(self._allgene_pred, axis=0),
                ctrl=np.stack(self._allgene_ctrl, axis=0),
            )
            all_written = all_path
        return deg_written, all_written


def allgene_r2_map(path: pathlib.Path, eps: float) -> dict[str, float]:
    if not path.exists():
        return {}
    data = np.load(path, allow_pickle=True)
    keys = data["condition_keys"]
    out = {}
    for i, key in enumerate(keys):
        true_lfc = log2_fold_change_counts(data["true"][i], data["ctrl"][i], eps=eps)
        pred_lfc = log2_fold_change_counts(data["pred"][i], data["ctrl"][i], eps=eps)
        out[str(key)] = safe_r2(true_lfc, pred_lfc)
    return out


def r2_log2fc_from_count_means(
    true_pert: np.ndarray,
    pred_pert: np.ndarray,
    ctrl: np.ndarray,
    gene_idx: np.ndarray | slice | None = None,
    *,
    eps: float,
) -> float:
    if gene_idx is not None:
        true_pert = true_pert[gene_idx]
        pred_pert = pred_pert[gene_idx]
        ctrl = ctrl[gene_idx]
    true_lfc = log2_fold_change_counts(true_pert, ctrl, eps=eps)
    pred_lfc = log2_fold_change_counts(pred_pert, ctrl, eps=eps)
    return safe_r2(true_lfc, pred_lfc)


def rescore_condition_from_means(
    true_counts: np.ndarray,
    pred_counts: np.ndarray,
    ctrl_counts: np.ndarray,
    deg_idx: np.ndarray,
    *,
    eps: float,
) -> dict[str, float]:
    """Recompute headline metrics from cached count-scale means (mean R² unchanged vs log1p path)."""
    true_log1p = np.log1p(true_counts)
    pred_log1p = np.log1p(pred_counts)
    ctrl_log1p = np.log1p(ctrl_counts)
    return condition_r2_all_and_deg(true_log1p, pred_log1p, ctrl_log1p, deg_idx, eps=eps)
