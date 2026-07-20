#!/usr/bin/env python3
"""Regenerate sci-Plex metrics.csv from an existing Phase-C checkpoint (no retraining)."""

from __future__ import annotations

import os
import pathlib
import sys
import time

import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn
from sklearn.metrics import r2_score
from transformers import AutoModel, AutoTokenizer

os.environ["TOKENIZERS_PARALLELISM"] = "false"

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "madrix"))

import cpa
from configs.sciplex3_chemcpa import ae_hparams

DATA = ROOT / "datasets"
RES = ROOT / "madrix" / "results"
SAVE = ROOT / "lightning_logs" / "sciplex3_a549_molformer"
CONTROL = "control"
TOPN = [10, 20, 50]


def main() -> None:
    if not SAVE.exists():
        raise FileNotFoundError(f"Phase-C checkpoint not found: {SAVE}")
    t0 = time.time()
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
    m0 = cpa.CPA(adata=adata, split_key="split", train_split="train", valid_split="valid", test_split="ood", **ae_hparams)
    q = [d for d in m0.pert_encoder.keys() if d != "<PAD>"]
    sm = [m0.pert_smiles_map[d] for d in q]
    tok = AutoTokenizer.from_pretrained("DeepChem/MoLFormer-c3-1.1B", trust_remote_code=True)
    mol = AutoModel.from_pretrained("DeepChem/MoLFormer-c3-1.1B", deterministic_eval=True, trust_remote_code=True).eval()
    emb_arr = np.zeros((len(sm), 768), np.float32)
    with torch.no_grad():
        for i in range(0, len(sm), 64):
            enc = tok(sm[i : i + 64], padding=True, truncation=True, max_length=128, return_tensors="pt")
            emb_arr[i : i + len(sm[i : i + 64])] = mol(**enc).pooler_output.numpy()
    emb = nn.Embedding(len(m0.pert_encoder), 768, padding_idx=0)
    emb.weight.data.copy_(torch.tensor(np.concatenate([np.zeros((1, 768), np.float32), emb_arr], 0)))
    emb.weight.requires_grad = False

    model = cpa.CPA(
        adata=adata,
        split_key="split",
        train_split="train",
        valid_split="valid",
        test_split="ood",
        drug_embeddings=emb,
        **ae_hparams,
    )
    model.load_from_checkpoint(str(SAVE))
    model.predict(adata, batch_size=2048)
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
        for n in TOPN:
            di = np.where(np.isin(adata.var_names, adata.uns["rank_genes_groups_cov"][key][:n]))[0]
            rows.append(
                dict(
                    drug=drug,
                    dose=dose,
                    split=split,
                    n_top=n,
                    n_cells=cc.n_obs,
                    r2_mean_deg=r2_score(xt[:, di].mean(0), xp[:, di].mean(0)),
                    r2_var_deg=r2_score(xt[:, di].var(0), xp[:, di].var(0)),
                    r2_mean_lfc_deg=r2_score(xt[:, di].mean(0) - xc[:, di].mean(0), xp[:, di].mean(0) - xc[:, di].mean(0)),
                )
            )
    out = pd.DataFrame(rows)
    out.to_csv(RES / "metrics.csv", index=False)
    print(f"wrote {RES / 'metrics.csv'} ({len(out)} rows) in {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
