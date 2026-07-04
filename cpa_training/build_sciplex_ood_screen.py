#!/usr/bin/env python3
"""Compute OOD drug effect-magnitude screen table for sci-Plex figure panels."""

from __future__ import annotations

import argparse
import os
import pathlib
import sys

import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn
from sklearn.metrics import r2_score
from transformers import AutoModel, AutoTokenizer

os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cpa_training"))

from configs.sciplex3_chemcpa import ae_hparams  # noqa: E402
import cpa  # noqa: E402

DEFAULT_DATA = ROOT / "datasets" / "sciplex3_a549_cpa.h5ad"
DEFAULT_MODEL = ROOT / "lightning_logs" / "sciplex3_a549_molformer"
DEFAULT_OUT = ROOT / "cpa_training" / "results" / "sciplex_ood_screen.csv"
CONTROL = "control"
OOD_DOSE_UM = 10.0


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build sci-Plex OOD effect-magnitude screen CSV.")
    p.add_argument("--data", type=pathlib.Path, default=DEFAULT_DATA)
    p.add_argument("--model-dir", type=pathlib.Path, default=DEFAULT_MODEL)
    p.add_argument("--out", type=pathlib.Path, default=DEFAULT_OUT)
    p.add_argument("--dose-um", type=float, default=OOD_DOSE_UM)
    return p.parse_args()


def molformer_embeddings(model: cpa.CPA) -> nn.Embedding:
    drugs = [d for d in model.pert_encoder.keys() if d != "<PAD>"]
    smiles = [model.pert_smiles_map[d] for d in drugs]
    tok = AutoTokenizer.from_pretrained("DeepChem/MoLFormer-c3-1.1B", trust_remote_code=True)
    mol = AutoModel.from_pretrained(
        "DeepChem/MoLFormer-c3-1.1B", deterministic_eval=True, trust_remote_code=True
    ).eval()
    emb = np.zeros((len(smiles), 768), np.float32)
    with torch.no_grad():
        for i in range(0, len(smiles), 64):
            batch = smiles[i : i + 64]
            enc = tok(batch, padding=True, truncation=True, max_length=128, return_tensors="pt")
            emb[i : i + len(batch)] = mol(**enc).pooler_output.numpy()
    table = nn.Embedding(len(model.pert_encoder), 768, padding_idx=0)
    table.weight.data.copy_(
        torch.tensor(np.concatenate([np.zeros((1, 768), np.float32), emb], axis=0))
    )
    table.weight.requires_grad = False
    return table


def nearest_dose_rows(adata: sc.AnnData, drug: str, dose_um: float) -> sc.AnnData:
    sub = adata[(adata.obs["drug"] == drug) & (adata.obs["split"] == "ood")].copy()
    if sub.n_obs == 0:
        return sub
    doses = sub.obs["dose_value"].astype(float)
    target = dose_um * 1000.0  # nM in obs
    pick = float(doses.iloc[(doses - target).abs().argmin()])
    return sub[sub.obs["dose_value"] == pick].copy()


def main() -> None:
    args = parse_args()
    adata = sc.read_h5ad(args.data)
    adata.X = adata.layers["counts"].copy()

    cpa.CPA.setup_anndata(
        adata,
        perturbation_key="drug",
        dosage_key="log_dose",
        control_group=CONTROL,
        smiles_key="canonical_smiles",
        is_count_data=True,
        categorical_covariate_keys=[],
        deg_uns_key="rank_genes_groups_cov",
        deg_uns_cat_key="cov_drug",
        max_comb_len=1,
    )

    model = cpa.CPA.load(str(args.model_dir), adata=adata, use_gpu=False)
    model.predict(adata, batch_size=2048)

    ctrl = adata[adata.obs["drug"] == CONTROL]
    xc = np.log1p(np.asarray(ctrl.layers["counts"].todense()))

    ood_drugs = sorted(adata.obs.loc[adata.obs["split"] == "ood", "drug"].unique())
    rows = []
    for drug in ood_drugs:
        cc = nearest_dose_rows(adata, drug, args.dose_um)
        if cc.n_obs < 5:
            continue
        key = f"A549_{drug}"
        if key not in adata.uns["rank_genes_groups_cov"]:
            continue
        deg = list(adata.uns["rank_genes_groups_cov"][key][:20])
        di = np.where(np.isin(adata.var_names, deg))[0]
        xt = np.log1p(np.asarray(cc.layers["counts"].todense()))[:, di]
        xp = np.log1p(np.asarray(cc.obsm["CPA_pred"]))[:, di]
        t = xt.mean(0) - xc[:, di].mean(0)
        p = xp.mean(0) - xc[:, di].mean(0)
        rows.append(
            {
                "drug": drug,
                "short": drug.split(" (")[0],
                "dose_nM": float(cc.obs["dose_value"].iloc[0]),
                "n_cells": int(cc.n_obs),
                "true_mag": float(np.abs(t).mean()),
                "pred_mag": float(np.abs(p).mean()),
                "r2_lfc": float(r2_score(t, p)),
            }
        )

    out = pd.DataFrame(rows)
    if out.empty:
        raise RuntimeError("No OOD screen rows computed — check model and data paths.")
    pearson = float(np.corrcoef(out["true_mag"], out["pred_mag"])[0, 1])
    out["pearson_r"] = pearson
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(f"wrote {args.out} ({len(out)} drugs, r={pearson:.3f})")


if __name__ == "__main__":
    main()
