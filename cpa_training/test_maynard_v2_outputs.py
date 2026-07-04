#!/usr/bin/env python3
"""Structural and biological sanity checks for Maynard V2 outputs."""

from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd
import scanpy as sc

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_TISSUE = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready_v2.h5ad"
DEFAULT_RESULT = ROOT / "cpa_training" / "results" / "tissue_maynard_v2"
DEFAULT_SCIPLEX_QC = DEFAULT_RESULT / "sciplex3_tahoe5000_qc.json"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Check Maynard V2 annotations and model outputs.")
    p.add_argument("--tissue", type=pathlib.Path, default=DEFAULT_TISSUE)
    p.add_argument("--result-dir", type=pathlib.Path, default=DEFAULT_RESULT)
    p.add_argument("--sciplex-qc", type=pathlib.Path, default=DEFAULT_SCIPLEX_QC)
    p.add_argument("--strict-biological", action="store_true")
    return p.parse_args()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def check_annotations(tissue_path: pathlib.Path) -> dict[str, object]:
    adata = sc.read_h5ad(tissue_path)
    obs = adata.obs
    required_cols = [
        "primary_driver_gene",
        "driver_variant",
        "active_driver_genes",
        "cell_type_clean",
        "cell_state_clean",
        "tissue_role_v2",
        "prediction_support",
    ]
    missing = [c for c in required_cols if c not in obs.columns]
    require(not missing, f"Missing V2 annotation columns: {missing}")
    require("mutation_features_v2" in adata.obsm, "Missing obsm['mutation_features_v2']")
    mut_names = list(adata.uns["mutation_feature_names_v2"])
    if "MYC" in mut_names:
        myc = np.asarray(adata.obsm["mutation_features_v2"])[:, mut_names.index("MYC")]
        myc_state = obs["cell_state_clean"].astype(str).str.upper().eq("MYC")
        require(int(myc[myc_state].sum()) == 0, "MYC cell-state labels leaked into mutation_features_v2")
    train = obs[obs["tissue_role_v2"].eq("train_control")]
    require(train["treatment_state"].eq("TN").all(), "Non-TN cells found in V2 train_control")
    require(obs.loc[obs["tissue_role_v2"].eq("validation_observed"), "treatment_state"].isin(["TX", "RD", "PD"]).all(), "Validation observed cells must be TX/RD/PD")
    return {
        "annotation_cells": int(adata.n_obs),
        "train_control_cells": int((obs["tissue_role_v2"] == "train_control").sum()),
        "predictable_groups": int(
            train[train["tn_group_n"] >= 8]
            .groupby(["patient_id", "primary_driver_gene", "driver_variant", "cell_type_clean", "cell_state_clean"], observed=True)
            .ngroups
        ),
        "myc_positive_v2": int(np.asarray(adata.obsm["mutation_features_v2"])[:, mut_names.index("MYC")].sum()) if "MYC" in mut_names else 0,
    }


def check_sciplex(qc_path: pathlib.Path) -> dict[str, object]:
    if not qc_path.exists():
        return {"sciplex_qc": "missing"}
    qc = json.loads(qc_path.read_text())
    require(int(qc.get("matched_genes", 0)) >= 4500, "SciPlex Tahoe gene coverage below 4,500")
    return {"sciplex_matched_genes": int(qc["matched_genes"]), "sciplex_cells": int(qc.get("selected_cells", 0))}


def check_outputs(result_dir: pathlib.Path, strict_biological: bool) -> dict[str, object]:
    pred_path = result_dir / "celltype_driver_predictions.csv"
    gene_path = result_dir / "celltype_driver_gene_deltas_top.csv.gz"
    npz_path = result_dir / "celltype_driver_deltaX.npz"
    if not pred_path.exists():
        return {"model_outputs": "missing"}
    pred = pd.read_csv(pred_path)
    required = ["prediction_id", "primary_driver_gene", "driver_variant", "cell_type_clean", "cell_state_clean", "drug", "drug_target_class", "driver_matched_drug"]
    missing = [c for c in required if c not in pred.columns]
    require(not missing, f"Prediction table missing columns: {missing}")
    require(len(pred) > 0, "Prediction table is empty")
    require(gene_path.exists(), "Missing top gene delta table")
    genes = pd.read_csv(gene_path)
    require(len(genes) > 0, "Top gene delta table is empty")
    require(set(genes["direction"]) == {"up", "down"}, "Top gene delta table must include up and down directions")
    require(npz_path.exists(), "Missing deltaX npz")
    delta = np.load(npz_path, allow_pickle=False)["deltaX"]
    require(delta.shape[0] == len(pred), "deltaX rows do not match prediction rows")

    nonidentical = 0
    for _, sub in pred.groupby(["patient_id", "primary_driver_gene", "driver_variant", "cell_state_clean"], observed=True):
        if len(sub) < 2:
            continue
        idx = sub.index.to_numpy()
        if float(np.linalg.norm(delta[idx[0]] - delta[idx[1]])) > 1e-6:
            nonidentical += 1
    require(nonidentical > 0, "No tested prediction group has drug-specific non-identical deltas")

    matched = pred[pred["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])]
    diagnostics = {
        "prediction_rows": int(len(pred)),
        "gene_delta_rows": int(len(genes)),
        "matched_prediction_rows": int(len(matched)),
        "nonidentical_groups": int(nonidentical),
    }
    if len(matched):
        diagnostics["median_driver_matched_rank"] = float(matched["within_state_rank"].median())
    if strict_biological:
        require(len(matched) > 0, "No driver-matched drug rows found")
    return diagnostics


def main() -> None:
    args = parse_args()
    summary = {}
    summary.update(check_annotations(args.tissue))
    summary.update(check_sciplex(args.sciplex_qc))
    summary.update(check_outputs(args.result_dir, args.strict_biological))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
