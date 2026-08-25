#!/usr/bin/env python3
"""Harmonize raw sci-Plex3 A549 cells to Tahoe's 5,000-gene CPA space."""

from __future__ import annotations

import argparse
import json
import pathlib
import re

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from madrix.scripts.common.paths import DATA_QC_OUTPUT, REPO_ROOT
from madrix.scripts.modeling.run_tahoe15_fewshot_cv import CONTROL

ROOT = REPO_ROOT
DEFAULT_RAW = ROOT / "datasets" / "SrivatsanTrapnell2020_sciplex3.h5ad"
DEFAULT_READY = ROOT / "datasets" / "sciplex3_a549_cpa.h5ad"
DEFAULT_TAHOE = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUTPUT = ROOT / "datasets" / "sciplex3_a549_tahoe5000_cpa.h5ad"
DEFAULT_REPORT = DATA_QC_OUTPUT / "sciplex3_tahoe5000_qc.json"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Prepare sci-Plex3 A549 in Tahoe 5k gene space.")
    p.add_argument("--raw", type=pathlib.Path, default=DEFAULT_RAW)
    p.add_argument("--ready", type=pathlib.Path, default=DEFAULT_READY)
    p.add_argument("--tahoe", type=pathlib.Path, default=DEFAULT_TAHOE)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUTPUT)
    p.add_argument("--report", type=pathlib.Path, default=DEFAULT_REPORT)
    p.add_argument("--cell-line", default="A549")
    p.add_argument("--min-covered-genes", type=int, default=4500)
    p.add_argument("--valid-fraction", type=float, default=0.10)
    p.add_argument("--max-cells", type=int, default=0, help="0 means all selected cells; positive values stratified-subsample.")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def norm_name(value: object) -> str:
    text = str(value).strip().lower()
    text = text.replace("(+)", "(plus)").replace("+", "plus")
    text = re.sub(r"\s+", " ", text)
    return text


def display_drug(value: object) -> str:
    text = str(value).strip()
    text = text.replace("+", "plus")
    return text


def gene_maps(var: pd.DataFrame) -> tuple[dict[str, int], dict[str, int]]:
    ensembl = {}
    symbol = {}
    for i, (idx, row) in enumerate(var.iterrows()):
        for key in [idx, row.get("ensembl_id", ""), row.get("gene_id", "")]:
            key = str(key)
            if key.startswith("ENSG") and key not in ensembl:
                ensembl[key] = i
        for key in [idx, row.get("gene_symbol", ""), row.get("symbol", ""), row.get("gene", "")]:
            key = str(key).upper()
            if key and key != "NAN" and key not in symbol:
                symbol[key] = i
    return ensembl, symbol


def match_to_tahoe(raw_var: pd.DataFrame, tahoe_var: pd.DataFrame) -> pd.DataFrame:
    raw_ens, raw_sym = gene_maps(raw_var)
    rows = []
    used_raw = set()
    for tahoe_idx, (_, row) in enumerate(tahoe_var.iterrows()):
        ensembl = str(row.get("ensembl_id", ""))
        symbol = str(row.get("gene_symbol", "")).upper()
        raw_idx = None
        source = None
        if ensembl and ensembl in raw_ens:
            raw_idx = raw_ens[ensembl]
            source = "ensembl"
        elif symbol and symbol in raw_sym:
            raw_idx = raw_sym[symbol]
            source = "symbol"
        if raw_idx is not None and raw_idx not in used_raw:
            used_raw.add(raw_idx)
            rows.append(
                {
                    "tahoe_idx": tahoe_idx,
                    "raw_idx": raw_idx,
                    "ensembl_id": ensembl,
                    "gene_symbol": row.get("gene_symbol", ""),
                    "match_source": source,
                }
            )
    return pd.DataFrame(rows)


def smiles_map(ready_path: pathlib.Path) -> dict[str, str]:
    ready = sc.read_h5ad(ready_path, backed="r")
    obs = ready.obs
    mapping = {}
    for col in ["drug", "perturbation"]:
        if col not in obs.columns:
            continue
        for name, smiles in obs[[col, "canonical_smiles"]].drop_duplicates().itertuples(index=False):
            key = norm_name(name)
            smiles = str(smiles)
            if key and smiles and smiles.lower() != "nan":
                mapping[key] = smiles
    mapping[norm_name("control")] = "CS(=O)C"
    mapping[norm_name(CONTROL)] = "CS(=O)C"
    return mapping


def stratified_subsample(obs: pd.DataFrame, max_cells: int, seed: int) -> np.ndarray:
    if max_cells <= 0 or len(obs) <= max_cells:
        return np.arange(len(obs))
    rng = np.random.default_rng(seed)
    group_cols = ["perturbation", "dose_value"]
    selected = []
    target_per_group = max(1, int(np.ceil(max_cells / obs.groupby(group_cols, observed=True).ngroups)))
    for _, idx in obs.groupby(group_cols, observed=True).groups.items():
        local = np.asarray(list(idx), dtype=int)
        take = min(len(local), target_per_group)
        selected.extend(rng.choice(local, take, replace=False).tolist())
    selected = np.asarray(sorted(set(selected)), dtype=int)
    if len(selected) > max_cells:
        selected = np.asarray(sorted(rng.choice(selected, max_cells, replace=False)), dtype=int)
    return selected


def a549_mutation_vector(tahoe, mut_names: list[str]) -> np.ndarray:
    obs = tahoe.obs
    hits = np.where(obs["cell_name"].astype(str).values == "A549")[0]
    if len(hits) == 0 or "mutation_features" not in tahoe.obsm:
        return np.zeros(len(mut_names), dtype=np.float32)
    vals = np.asarray(tahoe.obsm["mutation_features"][hits])
    return (vals.mean(axis=0) > 0).astype(np.float32)


def build_split(obs: pd.DataFrame, valid_fraction: float, seed: int) -> np.ndarray:
    split = np.array(["train"] * len(obs), dtype=object)
    non_control = np.where(~obs["drug"].eq(CONTROL).values)[0]
    n_valid = int(valid_fraction * len(non_control))
    if n_valid > 0:
        rng = np.random.default_rng(seed)
        split[rng.choice(non_control, n_valid, replace=False)] = "valid"
    return split


def main() -> None:
    args = parse_args()
    raw = sc.read_h5ad(args.raw, backed="r")
    tahoe = sc.read_h5ad(args.tahoe)
    matches = match_to_tahoe(raw.var, tahoe.var)
    raw_obs = raw.obs
    cell_mask = raw_obs["cell_line"].astype(str).values == args.cell_line
    row_positions = np.where(cell_mask)[0]
    obs_selected = raw_obs.iloc[row_positions].copy()
    local_keep = stratified_subsample(obs_selected, args.max_cells, args.seed)
    row_positions = row_positions[local_keep]
    obs_selected = obs_selected.iloc[local_keep].copy()

    smap = smiles_map(args.ready)
    obs_selected["drug_original"] = obs_selected["perturbation"].astype(str)
    obs_selected["drug"] = obs_selected["drug_original"].map(display_drug)
    obs_selected.loc[obs_selected["drug_original"].str.lower().eq("control"), "drug"] = CONTROL
    obs_selected["canonical_smiles"] = obs_selected["drug_original"].map(lambda x: smap.get(norm_name(x), ""))
    obs_selected.loc[obs_selected["drug"].eq(CONTROL), "canonical_smiles"] = "CS(=O)C"
    known_smiles = obs_selected["canonical_smiles"].astype(str).ne("") & ~obs_selected["canonical_smiles"].astype(str).str.lower().eq("nan")
    dropped_missing_smiles = int((~known_smiles).sum())
    obs_selected = obs_selected.loc[known_smiles].copy()
    row_positions = row_positions[known_smiles.values]

    dose = pd.to_numeric(obs_selected["dose_value"], errors="coerce").fillna(0.0).astype(float)
    max_nonzero = float(dose[dose > 0].max()) if (dose > 0).any() else 1.0
    obs_selected["cpa_dose"] = np.where(dose > 0, np.log1p(dose) / np.log1p(max_nonzero), 0.0)
    obs_selected["dataset"] = "sciplex3"
    obs_selected["dataset_id"] = "sciplex3"
    obs_selected["context_id"] = args.cell_line
    obs_selected["cell_type_clean"] = obs_selected.get("celltype", pd.Series("A549", index=obs_selected.index)).astype(str)
    obs_selected["cell_state_clean"] = "A549_sciplex_calibration"
    obs_selected["cell_state_context"] = "A549_sciplex_calibration"
    obs_selected["patient_id"] = ""
    obs_selected["primary_driver_gene"] = "KRAS"
    obs_selected["driver_variant"] = "A549_DepMap_context"
    obs_selected["active_driver_genes"] = ""
    obs_selected["is_tissue_inference"] = False
    obs_selected["n_tn_cells"] = 0
    obs_selected["prediction_support"] = "sciplex_calibration"
    obs_selected["split"] = build_split(obs_selected, args.valid_fraction, args.seed)

    report = {
        "raw": str(args.raw),
        "ready_smiles_source": str(args.ready),
        "tahoe": str(args.tahoe),
        "output": str(args.output),
        "cell_line": args.cell_line,
        "selected_cells": int(len(obs_selected)),
        "dropped_missing_smiles": dropped_missing_smiles,
        "raw_genes": int(raw.n_vars),
        "tahoe_genes": int(tahoe.n_vars),
        "matched_genes": int(len(matches)),
        "matched_by": matches["match_source"].value_counts().to_dict() if not matches.empty else {},
        "split_counts": obs_selected["split"].value_counts().to_dict(),
        "dose_range": [float(obs_selected["cpa_dose"].min()), float(obs_selected["cpa_dose"].max())],
    }
    print(json.dumps(report, indent=2))
    if len(matches) < args.min_covered_genes:
        raise RuntimeError(f"Only {len(matches)} Tahoe genes matched; minimum is {args.min_covered_genes}")
    if args.dry_run:
        return

    raw_idx = matches["raw_idx"].to_numpy()
    tahoe_idx = matches["tahoe_idx"].to_numpy()
    sliced = raw[row_positions, raw_idx].to_memory()
    source_x = sp.csr_matrix(sliced.X).astype(np.float32)
    coo = source_x.tocoo()
    X = sp.coo_matrix((coo.data, (coo.row, tahoe_idx[coo.col])), shape=(source_x.shape[0], tahoe.n_vars)).tocsr()

    out = ad.AnnData(X=X, obs=obs_selected, var=tahoe.var.copy())
    out.layers["counts"] = X.copy()
    mut_names = list(tahoe.uns["mutation_feature_names"])
    mut = a549_mutation_vector(tahoe, mut_names)
    out.obsm["mutation_features"] = np.tile(mut, (out.n_obs, 1)).astype(np.float32)
    out.obsm["mutation_features_v2"] = out.obsm["mutation_features"].copy()
    out.uns["mutation_feature_names"] = mut_names
    out.uns["mutation_feature_names_v2"] = mut_names
    out.uns["gene_coverage"] = report
    out.uns["matched_genes"] = matches.to_dict(orient="list")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    out.write_h5ad(args.output)
    args.report.write_text(json.dumps(report, indent=2), encoding="utf-8")
    matches.to_csv(args.report.with_suffix(".matched_genes.csv"), index=False)
    print(f"wrote {args.output} {out.shape}")
    print(f"wrote {args.report}")


if __name__ == "__main__":
    main()
