#!/usr/bin/env python3
"""Train sci-Plex A549 chemCPA with RDKit Morgan fingerprints (ablation vs MoLFormer)."""

from __future__ import annotations

import argparse
import os
import pathlib
import sys
import time

import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn
from rdkit import Chem
from rdkit.Chem import AllChem
from sklearn.metrics import r2_score

os.environ["TOKENIZERS_PARALLELISM"] = "false"

ROOT = pathlib.Path(__file__).resolve().parents[1]
MADRIX = ROOT / "madrix"
sys.path.insert(0, str(MADRIX))
sys.path.insert(0, str(ROOT))

import cpa  # noqa: E402
from configs.sciplex3_chemcpa import ae_hparams, trainer_params, train_kwargs  # noqa: E402

DATA = ROOT / "datasets"
RES = MADRIX / "results"
LOGS = ROOT / "lightning_logs"
SAVE = LOGS / "sciplex3_a549_morgan"
CONTROL = "control"
TOPN = [10, 20, 50]
N_BITS = 2048


def morgan_embedding(pert_encoder: dict, smiles_map: dict) -> nn.Embedding:
    names = [d for d in pert_encoder.keys() if d != "<PAD>"]
    fps = []
    for drug in names:
        mol = Chem.MolFromSmiles(smiles_map[drug])
        if mol is None:
            raise ValueError(f"Unparseable SMILES for {drug}")
        fps.append(np.array(AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=N_BITS), dtype=np.float32))
    mat = np.vstack(fps)
    emb = nn.Embedding(len(pert_encoder), N_BITS, padding_idx=0)
    emb.weight.data.copy_(torch.tensor(np.concatenate([np.zeros((1, N_BITS), np.float32), mat], axis=0)))
    emb.weight.requires_grad = False
    return emb


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Sci-Plex Morgan fingerprint ablation vs MoLFormer Phase-C.")
    p.add_argument("--max-epochs", type=int, default=None, help="Override train_kwargs max_epochs (default: config 150)")
    p.add_argument("--predict-only", action="store_true", help="Skip training; metrics from existing checkpoint")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    t0 = time.time()
    print("=== MORGAN ABLATION START ===", flush=True)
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
    m0 = cpa.CPA(
        adata=adata,
        split_key="split",
        train_split="train",
        valid_split="valid",
        test_split="ood",
        **ae_hparams,
    )
    emb = morgan_embedding(m0.pert_encoder, m0.pert_smiles_map)
    print(f"Morgan embeddings: {emb.weight.shape}", flush=True)
    model = cpa.CPA(
        adata=adata,
        split_key="split",
        train_split="train",
        valid_split="valid",
        test_split="ood",
        drug_embeddings=emb,
        **ae_hparams,
    )
    print("=== TRAINING (Morgan 2048-d) ===", flush=True)
    kwargs = dict(train_kwargs)
    if args.max_epochs is not None:
        kwargs["max_epochs"] = args.max_epochs
    if not args.predict_only:
        model.train(plan_kwargs=trainer_params, save_path=str(SAVE), **kwargs)
        print(f"=== TRAINING DONE in {(time.time() - t0) / 3600:.1f} h ===", flush=True)
    else:
        if not SAVE.exists():
            raise FileNotFoundError(f"Checkpoint missing: {SAVE}")
        model = cpa.CPA.load(str(SAVE), adata=adata, use_gpu=False)
        print("=== PREDICT-ONLY from existing Morgan checkpoint ===", flush=True)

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
                    r2_mean_lfc_deg=r2_score(
                        xt[:, di].mean(0) - xc[:, di].mean(0),
                        xp[:, di].mean(0) - xc[:, di].mean(0),
                    ),
                )
            )
    out = pd.DataFrame(rows)
    out_path = RES / "sciplex_morgan_metrics.csv"
    out.to_csv(out_path, index=False)
    ood20 = out[(out["split"] == "ood") & (out["n_top"] == 20)]
    summary = {
        "representation": "morgan",
        "ood_median_r2_logfc": float(ood20["r2_mean_lfc_deg"].median()),
        "ood_median_r2_mean": float(ood20["r2_mean_deg"].median()),
        "n_rows": int(len(out)),
    }
    pd.DataFrame([summary]).to_csv(RES / "sciplex_morgan_summary.csv", index=False)
    print(f"wrote {out_path} ({len(out)} rows)", flush=True)
    print("OOD n_top=20 median R² logFC:", summary["ood_median_r2_logfc"], flush=True)
    print(f"=== MORGAN ABLATION COMPLETE in {(time.time() - t0) / 3600:.1f} h ===", flush=True)


if __name__ == "__main__":
    main()
