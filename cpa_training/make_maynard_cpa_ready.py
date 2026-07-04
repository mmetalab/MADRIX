#!/usr/bin/env python3
"""Harmonize Maynard tissue AnnData to Tahoe/CPA input space."""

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

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "datasets" / "tissue_maynard" / "maynard2020_3ca_raw.h5ad"
DEFAULT_TAHOE = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUTPUT = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready.h5ad"
DEFAULT_REPORT = ROOT / "cpa_training" / "results" / "tissue_maynard" / "maynard_cpa_ready_qc.json"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Create Maynard tissue CPA-ready h5ad.")
    p.add_argument("--input", type=pathlib.Path, default=DEFAULT_INPUT)
    p.add_argument("--tahoe", type=pathlib.Path, default=DEFAULT_TAHOE)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUTPUT)
    p.add_argument("--report", type=pathlib.Path, default=DEFAULT_REPORT)
    p.add_argument("--input-scale", choices=["auto", "linear", "log1p"], default="auto")
    p.add_argument("--min-covered-genes", type=int, default=2000)
    p.add_argument("--warn-covered-genes", type=int, default=3000)
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def mat_to_dense(x) -> np.ndarray:
    if sp.issparse(x):
        return x.toarray()
    return np.asarray(x)


def find_column(obs: pd.DataFrame, patterns: list[str]) -> str | None:
    for col in obs.columns:
        c = str(col).lower()
        if any(re.search(p, c) for p in patterns):
            return col
    return None


def text_series(obs: pd.DataFrame, columns: list[str] | None = None) -> pd.Series:
    if columns is None:
        columns = list(obs.columns)
    if not columns:
        return pd.Series("", index=obs.index)
    return obs[columns].astype(str).agg(" ".join, axis=1)


def clean_id(values: pd.Series, fallback_prefix: str) -> pd.Series:
    out = values.astype(str).replace({"nan": "", "None": "", "": np.nan})
    missing = out.isna()
    out.loc[missing] = [f"{fallback_prefix}_{i}" for i in np.where(missing)[0]]
    return out.str.replace(r"\s+", "_", regex=True)


def infer_treatment_state(obs: pd.DataFrame) -> pd.Series:
    candidate_cols = [
        c
        for c in obs.columns
        if any(term in str(c).lower() for term in ["state", "time", "treat", "response", "status", "sample"])
    ]
    text = text_series(obs, candidate_cols if candidate_cols else None).str.lower()
    state = pd.Series("unknown", index=obs.index, dtype=object)
    token = r"(?:^|[^a-z0-9]){}(?:[^a-z0-9]|$)"
    state[text.str.contains(token.format("pd") + r"|progress|resistan", regex=True, na=False)] = "PD"
    state[text.str.contains(token.format("rd") + r"|residual|respond", regex=True, na=False)] = "RD"
    state[text.str.contains(token.format("tn") + r"|naive|baseline|pre[-_ ]?treat", regex=True, na=False)] = "TN"
    tx = text.str.contains(r"treated|targeted_rx|osimertinib|alectinib|erlotinib|crizotinib|trametinib", regex=True, na=False)
    state[state.eq("unknown") & tx] = "TX"
    return state


def infer_driver_group(obs: pd.DataFrame) -> pd.Series:
    candidate_cols = [
        c
        for c in obs.columns
        if any(
            term in str(c).lower()
            for term in ["driver", "mutation", "genetic", "hormonal", "therapy", "treat", "rx", "patient", "sample"]
        )
    ]
    text = text_series(obs, candidate_cols if candidate_cols else None).str.upper()
    driver = pd.Series("unknown", index=obs.index, dtype=object)
    gene_patterns = {
        "EGFR": r"EGFR|OSIMERTINIB|ERLOTINIB|GEFITINIB|AFATINIB",
        "ALK": r"\bALK\b|ALECTINIB|CRIZOTINIB|CERITINIB|LORLATINIB",
        "BRAF": r"BRAF|DABRAFENIB|TRAMETINIB",
        "ROS1": r"ROS1",
        "KRAS": r"KRAS",
    }
    hits_by_gene = {gene: text.str.contains(pattern, regex=True, na=False) for gene, pattern in gene_patterns.items()}
    for gene, hits in hits_by_gene.items():
        driver[hits] = gene
    multi = pd.DataFrame(hits_by_gene).sum(axis=1) > 1
    driver[multi] = "multiple"
    return driver


def infer_malignant(obs: pd.DataFrame) -> tuple[pd.Series, str]:
    col = find_column(obs, [r"malignan", r"tumou?r", r"cancer", r"cell.*type", r"cn[av]"])
    if col is None:
        return pd.Series(False, index=obs.index), "missing"
    text = obs[col].astype(str).str.lower()
    malignant = text.str.contains("malignant|tumou?r|cancer", regex=True, na=False)
    if malignant.sum() == 0 and "cell" in str(col).lower():
        malignant = text.str.contains("epithelial", regex=True, na=False)
    return malignant.astype(bool), col


def standardize_obs(obs: pd.DataFrame) -> pd.DataFrame:
    out = obs.copy()
    patient_col = find_column(out, [r"patient", r"donor", r"case", r"subject"])
    sample_col = find_column(out, [r"sample", r"biopsy", r"specimen"])
    state_col = find_column(out, [r"cell.*state", r"subtype", r"program", r"cluster"])
    mp_assignment_col = "mp_assignment" if "mp_assignment" in out.columns else None
    mp_top_col = "mp_top" if "mp_top" in out.columns else None
    type_col = find_column(out, [r"cell.*type", r"annotation", r"lineage"])

    if patient_col is not None:
        out["patient_id"] = clean_id(out[patient_col], "patient")
    elif sample_col is not None:
        out["patient_id"] = clean_id(out[sample_col].astype(str).str.split(r"[_-]").str[0], "patient")
    else:
        out["patient_id"] = "patient_unknown"

    out["sample_id"] = clean_id(out[sample_col], "sample") if sample_col is not None else out["patient_id"]
    out["treatment_state"] = infer_treatment_state(out)
    out["driver_group"] = infer_driver_group(out)
    malignant, source = infer_malignant(out)
    out["cell_type"] = out[type_col].astype(str) if type_col is not None else "unknown"
    broad_state = out[state_col].astype(str) if state_col is not None else out["cell_type"]
    malignant_state = broad_state.copy()
    if mp_top_col is not None:
        mp_top = out[mp_top_col].astype(str)
        ok = malignant & out[mp_top_col].notna() & ~mp_top.str.lower().isin(["nan", "none", ""])
        malignant_state.loc[ok] = mp_top.loc[ok]
    if mp_assignment_col is not None:
        mp_assignment = out[mp_assignment_col].astype(str)
        ok = malignant & out[mp_assignment_col].notna() & ~mp_assignment.str.lower().isin(["nan", "none", ""])
        malignant_state.loc[ok] = mp_assignment.loc[ok]
    malignant_state.loc[malignant & malignant_state.str.lower().isin(["nan", "none", ""])] = "Malignant_unassigned"
    out["malignant_state"] = malignant_state.astype(str)
    out["is_malignant"] = malignant.values
    out["malignant_source"] = source

    # Fill patient-level driver calls when only some rows expose the clinical label.
    patient_driver = (
        out[out["driver_group"] != "unknown"].groupby("patient_id", observed=True)["driver_group"].first()
    )
    out.loc[out["driver_group"].eq("unknown"), "driver_group"] = out.loc[
        out["driver_group"].eq("unknown"), "patient_id"
    ].map(patient_driver).fillna("unknown")

    role = pd.Series("context_only", index=out.index, dtype=object)
    role[out["is_malignant"] & out["treatment_state"].eq("TN")] = "train_control"
    role[out["is_malignant"] & out["treatment_state"].isin(["TX", "RD", "PD"])] = "validation_observed"
    out["tissue_role"] = role
    return out


def gene_lookup(var: pd.DataFrame) -> tuple[dict[str, int], dict[str, int]]:
    ensembl = {}
    symbol = {}
    for i, (idx, row) in enumerate(var.iterrows()):
        keys = [idx, row.get("ensembl_id", ""), row.get("gene_id", "")]
        for key in keys:
            key = str(key)
            if key.startswith("ENSG") and key not in ensembl:
                ensembl[key] = i
        syms = [idx, row.get("gene_symbol", ""), row.get("symbol", ""), row.get("gene", "")]
        for key in syms:
            key = str(key).upper()
            if key and key != "NAN" and key not in symbol:
                symbol[key] = i
    return ensembl, symbol


def match_genes(tissue_var: pd.DataFrame, tahoe_var: pd.DataFrame) -> pd.DataFrame:
    tissue_ens, tissue_sym = gene_lookup(tissue_var)
    rows = []
    used_tissue = set()
    for tahoe_idx, (_, row) in enumerate(tahoe_var.iterrows()):
        ensembl = str(row.get("ensembl_id", ""))
        symbol = str(row.get("gene_symbol", "")).upper()
        source = None
        tissue_idx = None
        if ensembl and ensembl in tissue_ens:
            tissue_idx = tissue_ens[ensembl]
            source = "ensembl"
        elif symbol and symbol in tissue_sym:
            tissue_idx = tissue_sym[symbol]
            source = "symbol"
        if tissue_idx is not None and tissue_idx not in used_tissue:
            used_tissue.add(tissue_idx)
            rows.append(
                {
                    "tahoe_idx": tahoe_idx,
                    "tissue_idx": tissue_idx,
                    "ensembl_id": ensembl,
                    "gene_symbol": row.get("gene_symbol", ""),
                    "match_source": source,
                }
            )
    return pd.DataFrame(rows)


def tahoe_median_library(tahoe_path: pathlib.Path) -> float:
    tahoe = sc.read_h5ad(tahoe_path, backed="r")
    counts = tahoe.layers["counts"]
    libs = np.asarray(counts.sum(axis=1)).ravel()
    return float(np.median(libs))


def harmonize_matrix(
    tissue: ad.AnnData,
    tahoe: ad.AnnData,
    matches: pd.DataFrame,
    input_scale: str,
    target_library: float,
):
    source = tissue.layers["tpm_or_3ca_expr"] if "tpm_or_3ca_expr" in tissue.layers else tissue.X
    matched = np.zeros((tissue.n_obs, tahoe.n_vars), dtype=np.float32)
    if not matches.empty:
        tissue_idx = matches["tissue_idx"].to_numpy()
        tahoe_idx = matches["tahoe_idx"].to_numpy()
        subset = source[:, tissue_idx]
        subset = mat_to_dense(subset).astype(np.float32)
        matched[:, tahoe_idx] = subset

    max_val = float(np.nanmax(matched)) if matched.size else 0.0
    scale = input_scale
    if scale == "auto":
        scale = "log1p" if max_val <= 50 else "linear"
    linear = np.expm1(matched) if scale == "log1p" else matched
    linear = np.clip(linear, 0, None)
    libs = linear.sum(axis=1)
    pseudo = np.zeros_like(linear, dtype=np.float32)
    ok = libs > 0
    pseudo[ok] = linear[ok] / libs[ok, None] * target_library
    return matched, pseudo, scale


def mutation_matrix(obs: pd.DataFrame, mut_names: list[str]) -> tuple[np.ndarray, pd.Series]:
    M = np.zeros((len(obs), len(mut_names)), dtype=np.float32)
    source = pd.Series("unknown_or_unavailable", index=obs.index, dtype=object)
    text = text_series(obs).str.upper()
    for j, gene in enumerate(mut_names):
        col = next((c for c in obs.columns if str(c).upper() == gene), None)
        if col is not None:
            vals = pd.to_numeric(obs[col], errors="coerce").fillna(0)
            M[:, j] = (vals > 0).astype(np.float32).values
            source[M[:, j] > 0] = f"metadata:{col}"
        hits = text.str.contains(rf"\b{re.escape(gene)}\b", regex=True, na=False)
        M[hits.values, j] = 1.0
        source[hits.values] = "metadata_text"
    return M, source


def main() -> None:
    args = parse_args()
    tissue = sc.read_h5ad(args.input)
    tahoe = sc.read_h5ad(args.tahoe, backed="r")
    matches = match_genes(tissue.var, tahoe.var)
    target_library = tahoe_median_library(args.tahoe)
    obs = standardize_obs(tissue.obs)
    mut_names = list(tahoe.uns["mutation_feature_names"])

    report = {
        "input": str(args.input),
        "tahoe": str(args.tahoe),
        "n_cells": int(tissue.n_obs),
        "n_tissue_genes": int(tissue.n_vars),
        "n_tahoe_genes": int(tahoe.n_vars),
        "matched_genes": int(len(matches)),
        "matched_by": matches["match_source"].value_counts().to_dict() if not matches.empty else {},
        "target_library_size": target_library,
        "role_counts": obs["tissue_role"].value_counts().to_dict(),
        "treatment_state_counts": obs["treatment_state"].value_counts().to_dict(),
        "driver_counts": obs["driver_group"].value_counts().to_dict(),
    }
    print(json.dumps(report, indent=2))

    if len(matches) < args.min_covered_genes:
        raise RuntimeError(
            f"Only {len(matches)} Tahoe genes matched; minimum is {args.min_covered_genes}"
        )
    if args.dry_run:
        return

    matched_expr, pseudo_counts, resolved_scale = harmonize_matrix(
        tissue,
        tahoe,
        matches,
        args.input_scale,
        target_library,
    )
    report["resolved_input_scale"] = resolved_scale
    report["low_coverage_warning"] = bool(len(matches) < args.warn_covered_genes)

    out = ad.AnnData(X=sp.csr_matrix(pseudo_counts), obs=obs, var=tahoe.var.copy())
    out.layers["pseudo_counts"] = sp.csr_matrix(pseudo_counts)
    out.layers["counts"] = sp.csr_matrix(pseudo_counts)
    out.layers["tpm_or_3ca_expr_harmonized"] = sp.csr_matrix(matched_expr)
    M, mut_source = mutation_matrix(out.obs, mut_names)
    out.obsm["mutation_features"] = M
    out.obs["mutation_source"] = mut_source
    out.uns["mutation_feature_names"] = mut_names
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
