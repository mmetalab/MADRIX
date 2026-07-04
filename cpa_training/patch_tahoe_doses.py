#!/usr/bin/env python3
"""Patch Tahoe lung h5ad with parsed dose metadata from sample_metadata."""

from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import scanpy as sc

from tahoe_metadata_utils import attach_tahoe_doses, load_sample_dose_table

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_IN = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUT = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_QC = ROOT / "cpa_training" / "results" / "tahoe_dose_patch_qc.json"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Attach Tahoe dose metadata to lung h5ad.")
    p.add_argument("--input", type=pathlib.Path, default=DEFAULT_IN)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUT)
    p.add_argument("--qc", type=pathlib.Path, default=DEFAULT_QC)
    p.add_argument("--in-place", action="store_true", help="overwrite input path")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    out_path = args.input if args.in_place else args.output
    adata = sc.read_h5ad(args.input)
    dose_table = load_sample_dose_table()
    obs = attach_tahoe_doses(adata.obs, dose_table)
    adata.obs["dose_value"] = obs["dose_value"].values
    adata.obs["log_dose"] = obs["log_dose"].values
    nonzero = float((adata.obs["dose_value"] > 0).mean())
    n_pairs = int(
        adata.obs.drop_duplicates(["plate", "drug"]).shape[0]
    )
    adata.uns["tahoe_dose_patch"] = {
        "source": "tahoebio/Tahoe-100M sample_metadata",
        "nonzero_fraction": nonzero,
        "unique_plate_drug_pairs": n_pairs,
        "median_dose_uM_nonzero": float(
            adata.obs.loc[adata.obs["dose_value"] > 0, "dose_value"].median()
            if nonzero > 0
            else 0.0
        ),
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out_path, compression="gzip")
    qc = {
        "input": str(args.input),
        "output": str(out_path),
        **adata.uns["tahoe_dose_patch"],
    }
    args.qc.parent.mkdir(parents=True, exist_ok=True)
    args.qc.write_text(json.dumps(qc, indent=2), encoding="utf-8")
    print(json.dumps(qc, indent=2))


if __name__ == "__main__":
    main()
