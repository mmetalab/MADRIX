#!/usr/bin/env python3
"""Create strict Maynard V2 annotations for cell-state/driver drug prediction."""

from __future__ import annotations

import argparse
import json
import pathlib
import re

import numpy as np
import pandas as pd
import scanpy as sc

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready.h5ad"
DEFAULT_OUTPUT = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready_v2.h5ad"
DEFAULT_REPORT = ROOT / "cpa_training" / "results" / "tissue_maynard_v2" / "maynard_v2_annotation_qc.json"

ACTIONABLE_DRIVER_ORDER = [
    "EGFR",
    "ALK",
    "ROS1",
    "BRAF",
    "KRAS",
    "MET",
    "RET",
    "ERBB2",
]

DRIVER_PATTERNS = {
    "EGFR": [
        (r"\bEGFR\b.*\b(?:DEL\s*19|DEL19|EX(?:ON)?\s*19|E746[_A-Z0-9]*DEL)\b", "EGFR del19"),
        (r"\bEGFR\b.*\bL858R\b", "EGFR L858R"),
        (r"\bEGFR\b.*\bT790M\b", "EGFR T790M"),
        (r"\bEGFR\b.*\bC797S\b", "EGFR C797S"),
        (r"\bEGFR\b", "EGFR"),
    ],
    "ALK": [(r"\bALK\b.*\bFUSION\b|\bALK\s+FUSION\b|\bALK\b", "ALK fusion")],
    "ROS1": [(r"\bROS1\b.*\bFUSION\b|\bROS1\s+FUSION\b|\bROS1\b", "ROS1 fusion")],
    "BRAF": [
        (r"\bBRAF\b.*\bV600E\b", "BRAF V600E"),
        (r"\bBRAF\b", "BRAF"),
    ],
    "KRAS": [
        (r"\bKRAS\b.*\bG12C\b", "KRAS G12C"),
        (r"\bKRAS\b.*\bG12D\b", "KRAS G12D"),
        (r"\bKRAS\b.*\bG12V\b", "KRAS G12V"),
        (r"\bKRAS\b", "KRAS"),
    ],
    "MET": [
        (r"\bMET\b.*\b(?:EX(?:ON)?\s*14|AMP|AMPLIFICATION)\b", "MET exon14/amplification"),
        (r"\bMET\b", "MET"),
    ],
    "RET": [(r"\bRET\b.*\bFUSION\b|\bRET\s+FUSION\b|\bRET\b", "RET fusion")],
    "ERBB2": [
        (r"\b(?:ERBB2|HER2)\b.*\b(?:INS|INSERTION|AMP|AMPLIFICATION)\b", "ERBB2 alteration"),
        (r"\b(?:ERBB2|HER2)\b", "ERBB2"),
    ],
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Add strict Maynard V2 driver/cell-state annotations.")
    p.add_argument("--input", type=pathlib.Path, default=DEFAULT_INPUT)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUTPUT)
    p.add_argument("--report", type=pathlib.Path, default=DEFAULT_REPORT)
    p.add_argument("--min-predict-cells", type=int, default=8)
    p.add_argument("--low-support-cells", type=int, default=20)
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def clean_text(value: object, default: str = "unknown") -> str:
    text = str(value).strip()
    if text.lower() in {"", "nan", "none", "null"}:
        return default
    return re.sub(r"\s+", " ", text)


def clinical_driver_columns(obs: pd.DataFrame) -> list[str]:
    keep = []
    for col in obs.columns:
        low = str(col).lower()
        is_clinical_genetic = low in {"genetic_hormonal_features"} or low.startswith("genetic_")
        is_exact_gene_column = str(col).upper() in set(ACTIONABLE_DRIVER_ORDER)
        if is_clinical_genetic or is_exact_gene_column:
            keep.append(col)
    return keep


def clinical_driver_text(obs: pd.DataFrame, cols: list[str]) -> pd.Series:
    if not cols:
        return pd.Series("", index=obs.index, dtype=object)
    return obs[cols].astype(str).replace({"nan": "", "None": ""}).agg(" ".join, axis=1).str.upper()


def parse_driver_row(text: str, mut_names: list[str]) -> tuple[str, str, str, list[str]]:
    genes = []
    variants = []
    for gene in ACTIONABLE_DRIVER_ORDER:
        for pattern, label in DRIVER_PATTERNS[gene]:
            if re.search(pattern, text, flags=re.IGNORECASE):
                genes.append(gene)
                variants.append(label)
                break

    active = [g for g in ACTIONABLE_DRIVER_ORDER if g in genes and g in mut_names]
    if not active:
        return "unknown", "unknown", "", []
    primary = active[0]
    primary_variants = [v for g, v in zip(genes, variants) if g == primary]
    driver_variant = primary_variants[0] if primary_variants else primary
    return primary, driver_variant, ";".join(active), active


def valid_annotation(value: object) -> bool:
    text = str(value).strip().lower()
    return text not in {"", "nan", "none", "null", "unknown"}


def build_cell_state(obs: pd.DataFrame) -> tuple[pd.Series, pd.Series]:
    cell_type = obs.get("cell_type", pd.Series("unknown", index=obs.index)).map(clean_text)
    subtype = obs.get("cell_subtype", cell_type).map(clean_text)
    mp_assignment = obs.get("mp_assignment", pd.Series("", index=obs.index))
    mp_top = obs.get("mp_top", pd.Series("", index=obs.index))
    is_malignant = obs["is_malignant"].astype(bool)

    state = subtype.copy()
    for source in [mp_top, mp_assignment]:
        source_clean = source.map(clean_text)
        ok = is_malignant & source.map(valid_annotation)
        state.loc[ok] = source_clean.loc[ok]
    state.loc[is_malignant & ~state.map(valid_annotation)] = "Malignant"
    state.loc[is_malignant & state.str.lower().eq("malignant")] = "Malignant"
    cell_type.loc[is_malignant] = "Malignant"
    return cell_type.astype(str), state.astype(str)


def add_v2_annotations(adata, min_predict_cells: int, low_support_cells: int):
    obs = adata.obs.copy()
    mut_names = list(adata.uns["mutation_feature_names"])
    driver_cols = clinical_driver_columns(obs)
    driver_text = clinical_driver_text(obs, driver_cols)

    parsed = [parse_driver_row(text, mut_names) for text in driver_text]
    obs["primary_driver_gene"] = [x[0] for x in parsed]
    obs["driver_variant"] = [x[1] for x in parsed]
    obs["active_driver_genes"] = [x[2] for x in parsed]
    obs["driver_annotation_source"] = "clinical_driver_fields:" + ",".join(driver_cols)
    obs.loc[obs["primary_driver_gene"].eq("unknown"), "driver_annotation_source"] = "unknown_or_unavailable"

    cell_type, cell_state = build_cell_state(obs)
    obs["cell_type_clean"] = cell_type
    obs["cell_state_clean"] = cell_state

    role = pd.Series("context_only", index=obs.index, dtype=object)
    malignant = obs["is_malignant"].astype(bool)
    role[malignant & obs["treatment_state"].eq("TN")] = "train_control"
    role[malignant & obs["treatment_state"].isin(["TX", "RD", "PD"])] = "validation_observed"
    obs["tissue_role_v2"] = role

    group_cols = ["patient_id", "primary_driver_gene", "driver_variant", "cell_type_clean", "cell_state_clean"]
    train_mask = obs["tissue_role_v2"].eq("train_control") & ~obs["primary_driver_gene"].eq("unknown")
    support = obs.loc[train_mask].groupby(group_cols, observed=True).size().rename("tn_group_n")
    group_index = pd.MultiIndex.from_frame(obs[group_cols])
    obs["tn_group_n"] = group_index.map(support).fillna(0).astype(int)
    obs["prediction_support"] = "not_predictable"
    obs.loc[malignant & obs["primary_driver_gene"].eq("unknown"), "prediction_support"] = "unknown_driver"
    obs.loc[malignant & ~obs["primary_driver_gene"].eq("unknown") & (obs["tn_group_n"] < min_predict_cells), "prediction_support"] = "insufficient_tn"
    obs.loc[
        malignant
        & ~obs["primary_driver_gene"].eq("unknown")
        & obs["tn_group_n"].between(min_predict_cells, low_support_cells - 1),
        "prediction_support",
    ] = "low_support"
    obs.loc[malignant & ~obs["primary_driver_gene"].eq("unknown") & (obs["tn_group_n"] >= low_support_cells), "prediction_support"] = "primary"
    obs["is_primary_prediction_group"] = malignant & obs["tn_group_n"].ge(min_predict_cells) & ~obs["primary_driver_gene"].eq("unknown")

    M = np.zeros((adata.n_obs, len(mut_names)), dtype=np.float32)
    gene_to_idx = {gene: i for i, gene in enumerate(mut_names)}
    for i, (_, _, _, active) in enumerate(parsed):
        for gene in active:
            if gene in gene_to_idx:
                M[i, gene_to_idx[gene]] = 1.0

    adata.obs = obs
    adata.obsm["mutation_features_v2"] = M
    adata.uns["mutation_feature_names_v2"] = mut_names
    return adata, driver_cols


def main() -> None:
    args = parse_args()
    adata = sc.read_h5ad(args.input)
    adata, driver_cols = add_v2_annotations(adata, args.min_predict_cells, args.low_support_cells)
    obs = adata.obs
    M = np.asarray(adata.obsm["mutation_features_v2"])
    mut_names = list(adata.uns["mutation_feature_names_v2"])
    myc_idx = mut_names.index("MYC") if "MYC" in mut_names else None
    report = {
        "input": str(args.input),
        "output": str(args.output),
        "clinical_driver_columns": driver_cols,
        "n_cells": int(adata.n_obs),
        "primary_driver_counts": obs["primary_driver_gene"].value_counts().to_dict(),
        "driver_variant_counts": obs["driver_variant"].value_counts().head(25).to_dict(),
        "cell_type_clean_counts": obs["cell_type_clean"].value_counts().to_dict(),
        "cell_state_clean_counts": obs["cell_state_clean"].value_counts().head(30).to_dict(),
        "tissue_role_v2_counts": obs["tissue_role_v2"].value_counts().to_dict(),
        "prediction_support_counts": obs["prediction_support"].value_counts().to_dict(),
        "predictable_train_groups": int(
            obs[obs["tissue_role_v2"].eq("train_control") & obs["is_primary_prediction_group"]]
            .groupby(["patient_id", "primary_driver_gene", "driver_variant", "cell_type_clean", "cell_state_clean"], observed=True)
            .ngroups
        ),
        "myc_mutation_positive_cells_v2": int(M[:, myc_idx].sum()) if myc_idx is not None else 0,
    }
    print(json.dumps(report, indent=2))
    if args.dry_run:
        return
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.output)
    args.report.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"wrote {args.output} {adata.shape}")
    print(f"wrote {args.report}")


if __name__ == "__main__":
    main()
