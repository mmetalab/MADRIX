#!/usr/bin/env python3
"""Leave-one-patient-out CV for Maynard V2 tissue application."""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import sys
import time

os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")
os.environ.setdefault("HF_HUB_OFFLINE", "1")

import pandas as pd
import scanpy as sc

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cpa_training"))

from run_maynard_tissue_v2_model import (  # noqa: E402
    combine_adata,
    driver_match_summary,
    evaluate_observed,
    load_drug_panel,
    prepare_sciplex,
    prepare_tahoe,
    program_scores,
    tissue_train_and_inference,
    train_model,
    as_bool,
)
import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
from run_maynard_tissue_v2_model import dense  # noqa: E402

DEFAULT_TISSUE = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready_v2.h5ad"
DEFAULT_OUTDIR = ROOT / "cpa_training" / "results" / "tissue_maynard_lopo"
DEFAULT_SUMMARY = DEFAULT_OUTDIR / "lopo_cv_summary.csv"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Maynard tissue leave-one-patient-out CV.")
    p.add_argument("--tissue", type=pathlib.Path, default=DEFAULT_TISSUE)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--summary", type=pathlib.Path, default=DEFAULT_SUMMARY)
    p.add_argument("--min-tn-cells", type=int, default=8)
    p.add_argument("--epochs", type=int, default=50)
    p.add_argument("--batch-size", type=int, default=512)
    p.add_argument("--predict-batch-size", type=int, default=1024)
    p.add_argument("--max-sciplex-cells", type=int, default=30_000)
    p.add_argument("--valid-fraction", type=float, default=0.10)
    p.add_argument("--min-control-cells", type=int, default=5)
    p.add_argument("--min-eval-cells", type=int, default=5)
    p.add_argument("--max-prediction-groups", type=int, default=None)
    p.add_argument("--max-drugs", type=int, default=None)
    p.add_argument("--drug-panel-csv", type=pathlib.Path, default=None)
    p.add_argument("--include-tahoe-kinase", action="store_true")
    p.add_argument("--embedding-cache", type=pathlib.Path, default=ROOT / "cpa_training" / "results" / "molformer_tissue_maynard_lopo_cache.npz")
    p.add_argument("--patients", default="auto", help="'auto' or comma-separated patient IDs")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--skip-completed", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--use-gpu", action="store_true")
    return p.parse_args()


def eligible_patients(tissue, min_tn: int) -> list[str]:
    train = tissue.obs[tissue.obs["tissue_role_v2"].eq("train_control")]
    counts = train.groupby("patient_id", observed=True).size()
    eligible = counts[counts >= min_tn].index.astype(str).tolist()
    return sorted([p for p in eligible if p and p != "nan"])


def write_fold_outputs(
    combined: ad.AnnData,
    tissue: ad.AnnData,
    holdout: str,
    outdir: pathlib.Path,
    args,
) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    mask = combined.obs["is_tissue_inference"].astype(bool).values
    infer = combined[mask]
    pred = np.log1p(np.asarray(infer.obsm["CPA_pred"]))
    base = np.log1p(dense(infer.X))
    delta = pred - base
    gene_names = np.asarray(
        infer.var["gene_symbol"].astype(str) if "gene_symbol" in infer.var else infer.var_names
    )

    pred_rows = []
    for i, (_, row) in enumerate(infer.obs.iterrows()):
        d = delta[i]
        pred_rows.append(
            {
                "holdout_patient": holdout,
                "prediction_id": f"{holdout}_P{i:04d}",
                "patient_id": row.get("patient_id", ""),
                "primary_driver_gene": row.get("primary_driver_gene", ""),
                "driver_variant": row.get("driver_variant", ""),
                "cell_type_clean": row.get("cell_type_clean", ""),
                "cell_state_clean": row.get("cell_state_clean", ""),
                "drug": row["drug"],
                "drug_target_class": row.get("drug_target_class", ""),
                "driver_matched_drug": as_bool(row.get("driver_matched_drug", False)),
                "n_tn_cells": int(row.get("n_tn_cells", 0)),
                "pred_delta_l2": float(np.linalg.norm(d)),
                **program_scores(d, gene_names),
            }
        )
    pred_df = pd.DataFrame(pred_rows)
    if not pred_df.empty:
        pred_df["response_score"] = pred_df["pred_delta_l2"]
        pred_df["within_state_rank"] = (
            pred_df.groupby(["patient_id", "cell_state_clean"], observed=True)["response_score"]
            .rank(ascending=False, method="first")
            .astype(int)
        )
    eval_df = evaluate_observed(tissue, pred_df, delta, gene_names, args)
    match_df = driver_match_summary(pred_df)

    pred_df.to_csv(outdir / "predictions.csv", index=False)
    if not eval_df.empty:
        eval_df["holdout_patient"] = holdout
        eval_df.to_csv(outdir / "observed_validation.csv", index=False)
    match_df.to_csv(outdir / "driver_match_summary.csv", index=False)
    np.savez_compressed(outdir / "deltaX.npz", deltaX=delta.astype(np.float32), genes=gene_names)

    summary = {
        "holdout_patient": holdout,
        "epochs": int(args.epochs),
        "n_predictions": int(len(pred_df)),
        "n_validation_rows": int(len(eval_df)),
        "n_strict_validation": int((eval_df["validation_scope"] == "strict_patient_state_drug").sum()) if not eval_df.empty else 0,
        "median_driver_matched_rank": float(
            pred_df.loc[pred_df["driver_matched_drug"], "within_state_rank"].median()
        )
        if not pred_df.empty and pred_df["driver_matched_drug"].any()
        else float("nan"),
    }
    if not eval_df.empty:
        for scope in eval_df["validation_scope"].unique():
            sub = eval_df[eval_df["validation_scope"] == scope]
            summary[f"{scope}_median_pearson"] = float(sub["pearson_delta"].median())
            summary[f"{scope}_median_cosine"] = float(sub["cosine_delta"].median())
            summary[f"{scope}_median_top100_up"] = float(sub["top100_up_overlap"].median())
            matched = sub[sub["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])]
            if len(matched):
                summary[f"{scope}_matched_median_pearson"] = float(matched["pearson_delta"].median())
    return summary


def run_fold(holdout: str, tissue, tahoe, sciplex, panel, args) -> dict:
    from argparse import Namespace

    fold_args = Namespace(**{**vars(args), "min_predict_cells": args.min_tn_cells})
    tissue_train, tissue_infer = tissue_train_and_inference(
        tissue,
        panel,
        fold_args,
        holdout_patients={holdout},
        predict_patients_only={holdout},
    )
    if tissue_infer.n_obs == 0:
        return {"holdout_patient": holdout, "status": "no_inference_groups"}

    parts = [tahoe]
    if sciplex is not None:
        parts.append(sciplex)
    parts.extend([tissue_train, tissue_infer])
    combined = combine_adata(parts)
    leakage = tissue_train.obs["patient_id"].astype(str).eq(holdout).sum()
    if leakage:
        raise RuntimeError(f"Leakage: {leakage} held-out cells in training for {holdout}")

    fold_args.model_dir = args.outdir / f"fold_{holdout}" / "model"
    fold_args.outdir = args.outdir / f"fold_{holdout}"
    if args.dry_run:
        return {
            "holdout_patient": holdout,
            "status": "dry_run",
            "n_train_tissue_cells": int(tissue_train.n_obs),
            "n_inference_rows": int(tissue_infer.n_obs),
        }

    train_model(combined, list(tissue.uns["mutation_feature_names_v2"]), fold_args)
    summary = write_fold_outputs(combined, tissue, holdout, fold_args.outdir, fold_args)
    summary["status"] = "ok"
    summary["n_train_tissue_cells"] = int(tissue_train.n_obs)
    summary["n_inference_rows"] = int(tissue_infer.n_obs)
    return summary


def main() -> None:
    args = parse_args()
    if args.smoke:
        args.epochs = min(args.epochs, 3)
        args.batch_size = min(args.batch_size, 256)
        args.max_sciplex_cells = min(args.max_sciplex_cells, 2000)
        args.max_drugs = args.max_drugs or 8
        args.max_prediction_groups = args.max_prediction_groups or 2

    args.min_predict_cells = args.min_tn_cells
    args.save_model = False

    t0 = time.time()
    tissue = sc.read_h5ad(args.tissue)
    patients = (
        eligible_patients(tissue, args.min_tn_cells)
        if args.patients == "auto"
        else [p.strip() for p in args.patients.split(",") if p.strip()]
    )
    if args.smoke:
        patients = patients[:2]

    tahoe = prepare_tahoe(
        ROOT / "datasets" / "tahoe_lung_full.h5ad",
        min_control_cells=args.min_control_cells,
        valid_fraction=args.valid_fraction,
    )
    sciplex = prepare_sciplex(
        ROOT / "datasets" / "sciplex3_a549_tahoe5000_cpa.h5ad",
        args.max_sciplex_cells,
        seed=0,
    )
    panel = load_drug_panel(tahoe, sciplex, args)

    print(f"LOPO patients ({len(patients)}): {', '.join(patients)}", flush=True)
    args.outdir.mkdir(parents=True, exist_ok=True)

    rows = []
    if args.skip_completed and args.summary.exists():
        prior = pd.read_csv(args.summary)
        rows = prior.to_dict(orient="records")

    for holdout in patients:
        if args.skip_completed and any(
            r.get("holdout_patient") == holdout
            and r.get("status") == "ok"
            and int(r.get("epochs", 0) or 0) >= int(args.epochs)
            for r in rows
        ):
            print(f"\n=== skip completed fold holdout={holdout} ===", flush=True)
            continue
        print(f"\n=== fold holdout={holdout} ===", flush=True)
        t_fold = time.time()
        row = run_fold(holdout, tissue, tahoe, sciplex, panel, args)
        row["elapsed_min"] = (time.time() - t_fold) / 60.0
        rows = [r for r in rows if r.get("holdout_patient") != holdout]
        rows.append(row)
        print(json.dumps(row, indent=2), flush=True)
        pd.DataFrame(rows).to_csv(args.summary, index=False)

    manifest = {
        "patients": patients,
        "epochs": args.epochs,
        "min_tn_cells": args.min_tn_cells,
        "drug_panel_size": int(len(panel)),
        "elapsed_min": (time.time() - t0) / 60.0,
        "folds": rows,
    }
    (args.outdir / "lopo_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\n=== LOPO DONE {(time.time() - t0) / 60:.1f} min ===", flush=True)
    print(f"wrote {args.summary}")


if __name__ == "__main__":
    main()
