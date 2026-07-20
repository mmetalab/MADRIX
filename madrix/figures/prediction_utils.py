"""Load Phase-C checkpoint predictions for figure builders."""

from __future__ import annotations

import os
import pathlib
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import pearsonr
from sklearn.metrics import r2_score

ROOT = pathlib.Path(__file__).resolve().parents[2]
MADRIX = ROOT / "madrix"
sys.path.insert(0, str(MADRIX))
sys.path.insert(0, str(ROOT))  # vendored cpa

import cpa  # noqa: E402

DATA = ROOT / "datasets"
CHECKPOINT = ROOT / "lightning_logs" / "sciplex3_a549_molformer"
CONTROL = "control"
PER_CONDITION_CACHE = MADRIX / "results" / "sciplex_per_condition_metrics.csv"
GIVINOSTAT_CACHE = MADRIX / "results" / "sciplex_givinostat_logfc.npz"

_MODEL_CACHE: dict[str, object] = {}


def _load_model_and_adata():
    if "model" in _MODEL_CACHE:
        return _MODEL_CACHE["model"], _MODEL_CACHE["adata"]
    os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")
    adata = sc.read_h5ad(DATA / "sciplex3_a549_cpa.h5ad")
    adata.X = adata.layers["counts"].copy()
    cpa.CPA.setup_anndata(
        adata,
        perturbation_key="drug",
        dosage_key="log_dose",
        control_group=CONTROL,
        batch_key=None,
        smiles_key="canonical_smiles",
        is_count_data=True,
        categorical_covariate_keys=[],
        deg_uns_key="rank_genes_groups_cov",
        deg_uns_cat_key="cov_drug",
        max_comb_len=1,
    )
    model = cpa.CPA.load(str(CHECKPOINT), adata=adata, use_gpu=False)
    model.predict(adata, batch_size=2048)
    _MODEL_CACHE["model"] = model
    _MODEL_CACHE["adata"] = adata
    return model, adata


def _write_per_condition_cache(n_top: int = 20) -> pd.DataFrame:
    _, adata = _load_model_and_adata()
    ctrl = adata[adata.obs["drug"] == CONTROL]
    xc = np.log1p(np.asarray(ctrl.layers["counts"].todense()))
    rows = []
    conds = adata.obs.drop_duplicates(["drug", "dose_value"])
    conds = conds[conds["drug"] != CONTROL]
    for _, r in conds.iterrows():
        drug, dose, split = r["drug"], r["dose_value"], r["split"]
        key = f"A549_{drug}"
        if key not in adata.uns["rank_genes_groups_cov"]:
            continue
        cc = adata[(adata.obs["drug"] == drug) & (adata.obs["dose_value"] == dose)]
        if cc.n_obs < 5:
            continue
        xt = np.log1p(np.asarray(cc.layers["counts"].todense()))
        xp = np.log1p(np.asarray(cc.obsm["CPA_pred"]))
        di = np.where(np.isin(adata.var_names, adata.uns["rank_genes_groups_cov"][key][:n_top]))[0]
        true_lfc = xt[:, di].mean(0) - xc[:, di].mean(0)
        pred_lfc = xp[:, di].mean(0) - xc[:, di].mean(0)
        pr, _ = pearsonr(true_lfc, pred_lfc)
        rows.append(
            dict(
                drug=drug,
                dose=dose,
                split=split,
                pearson_lfc=float(pr),
                r2_lfc=float(r2_score(true_lfc, pred_lfc)),
                effect_mag=float(np.abs(true_lfc).mean()),
            )
        )
    df = pd.DataFrame(rows)
    PER_CONDITION_CACHE.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(PER_CONDITION_CACHE, index=False)
    return df


def split_pearson_table(n_top: int = 20) -> pd.DataFrame:
    if PER_CONDITION_CACHE.exists():
        return pd.read_csv(PER_CONDITION_CACHE)
    return _write_per_condition_cache(n_top=n_top)


def drug_logfc_vectors(drug: str, dose: float = 10000.0, n_top: int = 50) -> tuple[np.ndarray, np.ndarray, list[str], float, float]:
    if GIVINOSTAT_CACHE.exists() and drug.startswith("Givinostat"):
        data = np.load(GIVINOSTAT_CACHE, allow_pickle=True)
        return (
            data["true_lfc"],
            data["pred_lfc"],
            list(data["genes"]),
            float(data["r2"]),
            float(data["pearson"]),
        )
    true_lfc, pred_lfc, genes, r2, pr = _compute_drug_logfc(drug, dose, n_top)
    if drug.startswith("Givinostat"):
        np.savez_compressed(
            GIVINOSTAT_CACHE,
            true_lfc=true_lfc,
            pred_lfc=pred_lfc,
            genes=np.array(genes),
            r2=r2,
            pearson=pr,
        )
    return true_lfc, pred_lfc, genes, r2, pr


def _compute_drug_logfc(drug: str, dose: float, n_top: int):
    _, adata = _load_model_and_adata()
    key = f"A549_{drug}"
    if key not in adata.uns["rank_genes_groups_cov"]:
        raise KeyError(f"Missing DEG key {key}")
    cc = adata[(adata.obs["drug"] == drug) & (adata.obs["dose_value"] == dose)]
    ctrl = adata[adata.obs["drug"] == CONTROL]
    if cc.n_obs < 5:
        raise ValueError(f"Too few cells for {drug} @ {dose}")
    xt = np.log1p(np.asarray(cc.layers["counts"].todense()))
    xp = np.log1p(np.asarray(cc.obsm["CPA_pred"]))
    xc = np.log1p(np.asarray(ctrl.layers["counts"].todense()))
    genes = list(adata.uns["rank_genes_groups_cov"][key][:n_top])
    di = np.where(np.isin(adata.var_names, genes))[0]
    true_lfc = xt[:, di].mean(0) - xc[:, di].mean(0)
    pred_lfc = xp[:, di].mean(0) - xc[:, di].mean(0)
    r2 = float(r2_score(true_lfc, pred_lfc))
    pr, _ = pearsonr(true_lfc, pred_lfc)
    return true_lfc, pred_lfc, genes, r2, float(pr)
