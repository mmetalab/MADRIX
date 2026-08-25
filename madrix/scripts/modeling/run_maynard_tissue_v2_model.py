#!/usr/bin/env python3
"""Train/apply V2 cell-state and driver-aware CPA model to Maynard tissue."""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import re
import sys
import time

os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")
os.environ.setdefault("HF_HUB_OFFLINE", "1")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from madrix.scripts.common.paths import CACHE, LIGHTNING_LOGS, MODELING_OUTPUT, REPO_ROOT

ROOT = REPO_ROOT

import cpa  # noqa: E402
from madrix.scripts.common.mutation_embedding import MutationEmbedding, ordered_mutation_matrix  # noqa: E402
from madrix.scripts.modeling.configs.sciplex3_chemcpa import ae_hparams, trainer_params  # noqa: E402
from madrix.scripts.modeling.run_tahoe15_fewshot_cv import (  # noqa: E402
    CONTROL,
    drug_embedding,
    load_or_build_molformer_embeddings,
    reset_cpa_class_state,
)

DEFAULT_TISSUE = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready_v2.h5ad"
DEFAULT_TAHOE = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_SCIPLEX = ROOT / "datasets" / "sciplex3_a549_tahoe5000_cpa.h5ad"
DEFAULT_OUTDIR = MODELING_OUTPUT / "maynard_tissue_v2"
DEFAULT_MODEL_DIR = LIGHTNING_LOGS / "maynard_tissue_celltype_driver_cpa"
DEFAULT_EMBED_CACHE = CACHE / "molformer_tissue_maynard_v2_cache.npz"

CONTROL_DOSE = 0.0
TREATMENT_DOSE = 1.0
PRIMARY_DRIVER_ORDER = ["EGFR", "ALK", "ROS1", "BRAF", "KRAS", "MET", "RET", "ERBB2"]

DEFAULT_DRUG_TERMS = [
    "Osimertinib",
    "Erlotinib",
    "Gefitinib",
    "Afatinib",
    "Almonertinib",
    "Crizotinib",
    "Alectinib",
    "Ceritinib",
    "Lorlatinib",
    "Entrectinib",
    "Dabrafenib",
    "Vemurafenib",
    "Encorafenib",
    "Trametinib",
    "Cobimetinib",
    "Binimetinib",
    "Capmatinib",
    "Pralsetinib",
    "Lapatinib",
    "Neratinib",
    "Tucatinib",
    "Sotorasib",
    "Adagrasib",
]
KINASE_HINTS = ["tinib", "RAF", "MEK", "Crizotinib", "Trametinib"]

GENE_PROGRAMS = {
    "IFN_MHC": ["IFITM1", "IFITM2", "IFITM3", "ISG15", "IFIT1", "IFIT2", "IFIT3", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74"],
    "EMT": ["VIM", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "FN1", "ITGA5", "ITGB1", "COL1A1", "COL1A2", "TGFBI"],
    "cell_cycle": ["MKI67", "TOP2A", "UBE2C", "CCNB1", "CCNB2", "CDK1", "PCNA", "MCM2", "MCM5", "MCM7"],
    "stress_apoptosis": ["JUN", "FOS", "DDIT3", "ATF3", "HSPA1A", "HSPA1B", "BAX", "BBC3", "GADD45A", "NFKBIA"],
    "alveolar_epithelial": ["SFTPA1", "SFTPA2", "SFTPB", "SFTPC", "SLC34A2", "AGER", "EPCAM", "KRT8", "KRT18", "KRT19"],
    "AT1_like": ["HOPX", "AGER", "AQP5", "PDPN", "CAV1"],
    "MAPK_RTK": ["DUSP4", "DUSP5", "DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5", "FOS", "JUN", "AREG"],
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run V2 Maynard cell-state/driver tissue CPA.")
    p.add_argument("--tissue", type=pathlib.Path, default=DEFAULT_TISSUE)
    p.add_argument("--tahoe", type=pathlib.Path, default=DEFAULT_TAHOE)
    p.add_argument("--sciplex", type=pathlib.Path, default=DEFAULT_SCIPLEX)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--model-dir", type=pathlib.Path, default=DEFAULT_MODEL_DIR)
    p.add_argument("--embedding-cache", type=pathlib.Path, default=DEFAULT_EMBED_CACHE)
    p.add_argument("--drug-panel-csv", type=pathlib.Path, default=None)
    p.add_argument("--include-tahoe-kinase", action="store_true")
    p.add_argument("--no-sciplex", action="store_true")
    p.add_argument("--max-sciplex-cells", type=int, default=50_000, help="0 uses all harmonized sci-Plex cells.")
    p.add_argument("--epochs", type=int, default=80)
    p.add_argument("--batch-size", type=int, default=512)
    p.add_argument("--predict-batch-size", type=int, default=1024)
    p.add_argument("--valid-fraction", type=float, default=0.10)
    p.add_argument("--min-control-cells", type=int, default=5)
    p.add_argument("--min-predict-cells", type=int, default=8)
    p.add_argument("--low-support-cells", type=int, default=20)
    p.add_argument("--min-eval-cells", type=int, default=5)
    p.add_argument("--max-prediction-groups", type=int, default=None)
    p.add_argument("--max-drugs", type=int, default=None)
    p.add_argument("--save-model", action="store_true")
    p.add_argument("--use-gpu", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--smoke", action="store_true")
    return p.parse_args()


def display_path(path: pathlib.Path) -> str:
    resolved = path.resolve()
    try:
        return str(resolved.relative_to(ROOT))
    except ValueError:
        return str(resolved)


def dense(x) -> np.ndarray:
    if sp.issparse(x):
        return x.toarray()
    return np.asarray(x)


def safe_pearson(x: np.ndarray, y: np.ndarray) -> float:
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 2 or np.std(x[ok]) == 0 or np.std(y[ok]) == 0:
        return float("nan")
    return float(np.corrcoef(x[ok], y[ok])[0, 1])


def safe_cosine(x: np.ndarray, y: np.ndarray) -> float:
    ok = np.isfinite(x) & np.isfinite(y)
    denom = float(np.linalg.norm(x[ok]) * np.linalg.norm(y[ok]))
    if ok.sum() < 2 or denom == 0:
        return float("nan")
    return float(np.dot(x[ok], y[ok]) / denom)


def normalized_token(value: object) -> str:
    token = str(value).lower().split("(", 1)[0].strip()
    token = token.split()[0] if token else str(value).lower()
    token = token.replace("(s)-", "").replace("(r)-", "")
    return "".join(ch for ch in token if ch.isalnum())


def clean_drug_name(value: object) -> str:
    return str(value).replace("+", "plus")


def drug_target_class(drug: object) -> str:
    d = str(drug).lower()
    if any(x in d for x in ["osimertinib", "erlotinib", "gefitinib", "afatinib", "almonertinib"]):
        return "EGFR_TKI"
    if any(x in d for x in ["lapatinib", "neratinib", "tucatinib"]):
        return "ERBB2_EGFR_TKI"
    if any(x in d for x in ["crizotinib", "alectinib", "ceritinib", "lorlatinib", "brigatinib", "entrectinib"]):
        return "ALK_ROS1_TKI"
    if any(x in d for x in ["dabrafenib", "vemurafenib", "encorafenib", "trametinib", "binimetinib", "cobimetinib"]):
        return "BRAF_MEK"
    if any(x in d for x in ["sotorasib", "adagrasib"]):
        return "KRAS_G12C"
    if "capmatinib" in d or "tepotinib" in d:
        return "MET_TKI"
    if "pralsetinib" in d or "selpercatinib" in d:
        return "RET_TKI"
    if any(x in d for x in ["cabozantinib", "sunitinib", "regorafenib", "ponatinib", "fostamatinib", "fedratinib", "futibatinib", "pemigatinib", "erdafitinib", "infigratinib"]):
        return "multikinase"
    if "tinib" in d:
        return "other_kinase"
    return "other"


def driver_matched(primary_driver: object, target_class: object) -> bool:
    driver = str(primary_driver)
    klass = str(target_class)
    return (
        (driver == "EGFR" and klass in {"EGFR_TKI", "ERBB2_EGFR_TKI"})
        or (driver in {"ALK", "ROS1"} and klass == "ALK_ROS1_TKI")
        or (driver == "BRAF" and klass == "BRAF_MEK")
        or (driver == "KRAS" and klass == "KRAS_G12C")
        or (driver == "MET" and klass == "MET_TKI")
        or (driver == "RET" and klass == "RET_TKI")
        or (driver == "ERBB2" and klass == "ERBB2_EGFR_TKI")
    )


def as_bool(value: object) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    return str(value).strip().lower() in {"true", "1", "yes"}


def active_genes_from_mut(mut: np.ndarray, mut_names: list[str]) -> str:
    genes = [gene for gene, val in zip(mut_names, mut) if val > 0]
    ordered = [g for g in PRIMARY_DRIVER_ORDER if g in genes] + [g for g in genes if g not in PRIMARY_DRIVER_ORDER]
    return ";".join(ordered)


def primary_driver_from_mut(mut: np.ndarray, mut_names: list[str]) -> str:
    genes = active_genes_from_mut(mut, mut_names).split(";")
    for gene in PRIMARY_DRIVER_ORDER:
        if gene in genes:
            return gene
    return genes[0] if genes and genes[0] else "unknown"


def prepare_tahoe(path: pathlib.Path, min_control_cells: int, valid_fraction: float, seed: int = 0):
    tahoe = sc.read_h5ad(path)
    tahoe.X = tahoe.layers["counts"].copy()
    tahoe.obs["cell_name"] = tahoe.obs["cell_name"].astype(str)
    tahoe.obs["drug"] = tahoe.obs["drug"].astype(str).map(clean_drug_name)
    tahoe.obs["canonical_smiles"] = tahoe.obs["canonical_smiles"].astype(str)
    tahoe.obs.loc[tahoe.obs["drug"] == CONTROL, "canonical_smiles"] = "CS(=O)C"
    bad_drugs = (
        tahoe.obs.groupby("drug")["canonical_smiles"]
        .first()
        .pipe(lambda s: s[(s == "") | s.isna() | (s == "nan")])
        .index.tolist()
    )
    if bad_drugs:
        tahoe = tahoe[~tahoe.obs["drug"].isin(bad_drugs)].copy()
    tahoe.obs["dose_value"] = np.where(tahoe.obs["drug"].eq(CONTROL), CONTROL_DOSE, TREATMENT_DOSE)
    tahoe.obs["cpa_dose"] = tahoe.obs["dose_value"]
    tahoe.obs["dataset"] = "tahoe"
    tahoe.obs["dataset_id"] = "tahoe"
    tahoe.obs["context_id"] = tahoe.obs["cell_name"]
    tahoe.obs["cell_type_clean"] = "lung_cancer_cell_line"
    tahoe.obs["cell_state_clean"] = tahoe.obs["cell_name"]
    tahoe.obs["cell_state_context"] = "tahoe_cell_line"
    tahoe.obs["patient_id"] = ""
    tahoe.obs["driver_variant"] = "cell_line_context"
    tahoe.obs["is_tissue_inference"] = False
    tahoe.obs["prediction_support"] = "tahoe_training"
    tahoe.obs["n_tn_cells"] = 0
    mut_names = list(tahoe.uns["mutation_feature_names"])
    mut = np.asarray(tahoe.obsm["mutation_features"], dtype=np.float32)
    by_line = {}
    for line, idx in tahoe.obs.groupby("cell_name", observed=True).groups.items():
        pos = tahoe.obs.index.get_indexer(idx)
        by_line[str(line)] = (mut[pos].mean(axis=0) > 0).astype(np.float32)
    tahoe.obs["active_driver_genes"] = tahoe.obs["cell_name"].map(lambda x: active_genes_from_mut(by_line[str(x)], mut_names))
    tahoe.obs["primary_driver_gene"] = tahoe.obs["cell_name"].map(lambda x: primary_driver_from_mut(by_line[str(x)], mut_names))
    tahoe.obsm["mutation_features_v2"] = mut

    controls = tahoe.obs[tahoe.obs["drug"] == CONTROL].groupby("cell_name", observed=True).size()
    keep = [line for line in tahoe.obs["cell_name"].unique() if controls.get(line, 0) >= min_control_cells]
    tahoe = tahoe[tahoe.obs["cell_name"].isin(keep)].copy()

    split = np.array(["train"] * tahoe.n_obs, dtype=object)
    valid_pool = np.where(~tahoe.obs["drug"].eq(CONTROL).values)[0]
    n_valid = int(valid_fraction * len(valid_pool))
    if n_valid:
        rng = np.random.default_rng(seed)
        split[rng.choice(valid_pool, n_valid, replace=False)] = "valid"
    tahoe.obs["split"] = split
    return tahoe


def stratified_cap(adata, max_cells: int, seed: int):
    if max_cells <= 0 or adata.n_obs <= max_cells:
        return adata
    obs = adata.obs.reset_index(drop=True)
    rng = np.random.default_rng(seed)
    group_cols = ["drug", "dose_value"] if "dose_value" in obs.columns else ["drug"]
    target = max(1, int(np.ceil(max_cells / obs.groupby(group_cols, observed=True).ngroups)))
    selected = []
    for _, idx in obs.groupby(group_cols, observed=True).groups.items():
        local = np.asarray(list(idx), dtype=int)
        selected.extend(rng.choice(local, min(target, len(local)), replace=False).tolist())
    selected = np.asarray(sorted(set(selected)), dtype=int)
    if len(selected) > max_cells:
        selected = np.asarray(sorted(rng.choice(selected, max_cells, replace=False)), dtype=int)
    return adata[selected].copy()


def prepare_sciplex(path: pathlib.Path, max_cells: int, seed: int):
    sciplex = sc.read_h5ad(path)
    sciplex = stratified_cap(sciplex, max_cells, seed)
    sciplex.X = sciplex.layers["counts"].copy() if "counts" in sciplex.layers else sciplex.X.copy()
    sciplex.obs["drug"] = sciplex.obs["drug"].astype(str).map(clean_drug_name)
    sciplex.obs.loc[sciplex.obs["drug"].str.lower().eq("control"), "drug"] = CONTROL
    sciplex.obs.loc[sciplex.obs["drug"].eq(CONTROL), "canonical_smiles"] = "CS(=O)C"
    sciplex.obs["canonical_smiles"] = sciplex.obs["canonical_smiles"].astype(str)
    sciplex.obs["dataset"] = "sciplex3"
    sciplex.obs["dataset_id"] = "sciplex3"
    sciplex.obs["context_id"] = "A549"
    sciplex.obs["cell_state_context"] = "A549_sciplex_calibration"
    sciplex.obs["is_tissue_inference"] = False
    sciplex.obs["split"] = sciplex.obs["split"].astype(str)
    sciplex.obsm["mutation_features_v2"] = np.asarray(
        sciplex.obsm.get("mutation_features_v2", sciplex.obsm["mutation_features"]),
        dtype=np.float32,
    )
    return sciplex


def training_drug_table(*adatas) -> pd.DataFrame:
    rows = []
    for adata in adatas:
        if adata is None:
            continue
        tbl = adata.obs[["drug", "canonical_smiles", "dataset_id"]].drop_duplicates("drug").copy()
        tbl = tbl[tbl["drug"] != CONTROL]
        rows.append(tbl)
    out = pd.concat(rows, ignore_index=True)
    out["drug_l"] = out["drug"].astype(str).str.lower()
    out = out.sort_values("dataset_id").drop_duplicates("drug", keep="first")
    return out.reset_index(drop=True)


def load_drug_panel(tahoe, sciplex, args) -> pd.DataFrame:
    if args.drug_panel_csv is not None:
        panel = pd.read_csv(args.drug_panel_csv)
        required = {"drug", "canonical_smiles"}
        missing = required - set(panel.columns)
        if missing:
            raise ValueError(f"{args.drug_panel_csv} missing columns {sorted(missing)}")
        if "drug_tier" not in panel.columns:
            panel["drug_tier"] = "custom"
    else:
        table = training_drug_table(tahoe, sciplex)
        rows = []
        for term in DEFAULT_DRUG_TERMS:
            hits = table[table["drug_l"].str.contains(term.lower(), regex=False)]
            for _, row in hits.iterrows():
                rows.append({"drug": row["drug"], "canonical_smiles": row["canonical_smiles"], "drug_tier": "targeted_training_vocab"})
        if args.include_tahoe_kinase:
            for hint in KINASE_HINTS:
                hits = table[table["drug"].str.contains(hint, case=False, regex=False)]
                for _, row in hits.iterrows():
                    rows.append({"drug": row["drug"], "canonical_smiles": row["canonical_smiles"], "drug_tier": "kinase_training_vocab"})
        panel = pd.DataFrame(rows).drop_duplicates("drug")
    if args.max_drugs is not None:
        panel = panel.head(args.max_drugs)
    panel = panel.reset_index(drop=True)
    panel["drug_target_class"] = panel["drug"].map(drug_target_class)
    return panel


def tissue_train_and_inference(
    tissue,
    panel: pd.DataFrame,
    args,
    *,
    holdout_patients: set[str] | None = None,
    predict_patients_only: set[str] | None = None,
):
    holdout = set(holdout_patients or [])
    predict_only = set(predict_patients_only) if predict_patients_only is not None else None

    train_pool = tissue[tissue.obs["tissue_role_v2"].eq("train_control")].copy()
    if holdout:
        train = train_pool[~train_pool.obs["patient_id"].astype(str).isin(holdout)].copy()
    else:
        train = train_pool.copy()
    train.X = train.layers["counts"].copy() if "counts" in train.layers else train.X.copy()
    train.obs["dataset"] = "maynard_tissue"
    train.obs["dataset_id"] = "maynard_tissue"
    train.obs["context_id"] = train.obs["patient_id"].astype(str)
    train.obs["cell_state_context"] = train.obs["cell_state_clean"].astype(str)
    train.obs["drug"] = CONTROL
    train.obs["canonical_smiles"] = "CS(=O)C"
    train.obs["dose_value"] = CONTROL_DOSE
    train.obs["cpa_dose"] = CONTROL_DOSE
    train.obs["split"] = "train"
    train.obs["drug_tier"] = "control"
    train.obs["is_tissue_inference"] = False

    group_cols = [
        "patient_id",
        "primary_driver_gene",
        "driver_variant",
        "active_driver_genes",
        "cell_type_clean",
        "cell_state_clean",
        "prediction_support",
    ]
    if predict_only is not None:
        group_source = train_pool[
            train_pool.obs["patient_id"].astype(str).isin(predict_only)
            & train_pool.obs["is_primary_prediction_group"].astype(bool)
            & train_pool.obs["tn_group_n"].ge(args.min_predict_cells)
        ].copy()
    else:
        group_source = train[
            train.obs["is_primary_prediction_group"].astype(bool)
            & train.obs["tn_group_n"].ge(args.min_predict_cells)
        ].copy()
    groups = list(group_source.obs.groupby(group_cols, observed=True).groups.items())
    if args.max_prediction_groups is not None:
        groups = groups[: args.max_prediction_groups]

    xs = []
    obs_rows = []
    mut_rows = []
    for key, idx in groups:
        patient, primary, variant, active, cell_type, cell_state, support_label = key
        if predict_only is not None and str(patient) not in predict_only:
            continue
        idx_pos = group_source.obs.index.get_indexer(idx)
        counts = group_source.layers["counts"] if "counts" in group_source.layers else group_source.X
        base = dense(counts[idx_pos]).mean(axis=0)
        mut = np.asarray(group_source.obsm["mutation_features_v2"][idx_pos]).mean(axis=0)
        mut = (mut > 0).astype(np.float32)
        n_tn = int(len(idx))
        for _, drug in panel.iterrows():
            target_class = str(drug["drug_target_class"])
            xs.append(base)
            obs_rows.append(
                {
                    "dataset": "maynard_tissue",
                    "dataset_id": "maynard_tissue",
                    "context_id": str(patient),
                    "patient_id": str(patient),
                    "primary_driver_gene": str(primary),
                    "driver_variant": str(variant),
                    "active_driver_genes": str(active),
                    "cell_type_clean": str(cell_type),
                    "cell_state_clean": str(cell_state),
                    "cell_state_context": str(cell_state),
                    "drug": drug["drug"],
                    "canonical_smiles": drug["canonical_smiles"],
                    "drug_tier": drug.get("drug_tier", ""),
                    "drug_target_class": target_class,
                    "driver_matched_drug": driver_matched(primary, target_class),
                    "dose_value": TREATMENT_DOSE,
                    "cpa_dose": TREATMENT_DOSE,
                    "split": "ood",
                    "is_tissue_inference": True,
                    "n_tn_cells": n_tn,
                    "prediction_support": str(support_label),
                    "prediction_group_id": "|".join(map(str, [patient, primary, variant, cell_state])),
                }
            )
            mut_rows.append(mut)

    infer = ad.AnnData(
        X=sp.csr_matrix(np.asarray(xs, dtype=np.float32)),
        obs=pd.DataFrame(obs_rows),
        var=train.var.copy(),
    )
    infer.layers["counts"] = infer.X.copy()
    infer.obsm["mutation_features_v2"] = np.asarray(mut_rows, dtype=np.float32)
    return train, infer


def ensure_obs_columns(adata, columns: list[str]) -> None:
    for col in columns:
        if col not in adata.obs:
            adata.obs[col] = ""


def combine_adata(parts: list[ad.AnnData]):
    obs_cols = sorted(set().union(*[set(x.obs.columns) for x in parts]))
    for part in parts:
        ensure_obs_columns(part, obs_cols)
    mut = [np.asarray(part.obsm["mutation_features_v2"], dtype=np.float32) for part in parts]
    combined = ad.concat(parts, join="inner", merge="same", index_unique="-")
    combined.X = combined.layers["counts"].copy() if "counts" in combined.layers else combined.X.copy()
    combined.obsm["mutation_features_v2"] = np.vstack(mut).astype(np.float32)
    for col in ["drug", "canonical_smiles", "context_id", "dataset_id", "cell_state_context", "split"]:
        combined.obs[col] = combined.obs[col].astype(str)
    combined.obs["cpa_dose"] = combined.obs["cpa_dose"].astype(float)
    combined.obs["is_tissue_inference"] = combined.obs["is_tissue_inference"].fillna(False).astype(bool)
    return combined


def context_mutations(combined, mut_names: list[str]) -> dict[str, np.ndarray]:
    out = {}
    for context, idx in combined.obs.groupby("context_id", observed=True).groups.items():
        pos = combined.obs.index.get_indexer(idx)
        vals = np.asarray(combined.obsm["mutation_features_v2"][pos])
        out[str(context)] = (vals.mean(axis=0) > 0).astype(np.float32)
    return out


def train_model(combined, mut_names, args):
    reset_cpa_class_state()
    covariates = ["context_id", "dataset_id", "cell_state_context"]
    cpa.CPA.setup_anndata(
        combined,
        perturbation_key="drug",
        dosage_key="cpa_dose",
        control_group=CONTROL,
        smiles_key="canonical_smiles",
        is_count_data=True,
        categorical_covariate_keys=covariates,
        deg_uns_key=None,
        max_comb_len=1,
    )
    probe = cpa.CPA(
        adata=combined,
        split_key="split",
        train_split="train",
        valid_split="valid",
        test_split="ood",
        **ae_hparams,
    )
    smiles_to_vec = load_or_build_molformer_embeddings(combined, args.embedding_cache)
    model = cpa.CPA(
        adata=combined,
        split_key="split",
        train_split="train",
        valid_split="valid",
        test_split="ood",
        drug_embeddings=drug_embedding(probe, smiles_to_vec),
        **ae_hparams,
    )
    mut_by_context = context_mutations(combined, mut_names)
    ordered = ordered_mutation_matrix(model.covars_encoder["context_id"], mut_by_context, len(mut_names))
    model.module.covars_embeddings["context_id"] = MutationEmbedding(ordered, ae_hparams["n_latent"], hidden=64)
    save_path = str(args.model_dir) if args.save_model else False
    model.train(
        plan_kwargs=trainer_params,
        max_epochs=args.epochs,
        use_gpu=args.use_gpu,
        batch_size=args.batch_size,
        early_stopping_patience=10,
        check_val_every_n_epoch=5 if args.epochs > 3 else 1,
        save_path=save_path,
    )
    model.predict(combined, batch_size=args.predict_batch_size)
    return model


def program_scores(delta: np.ndarray, gene_names: np.ndarray) -> dict[str, float]:
    lookup = {g.upper(): i for i, g in enumerate(gene_names)}
    scores = {}
    for name, genes in GENE_PROGRAMS.items():
        idx = [lookup[g] for g in genes if g in lookup]
        scores[f"program_{name}"] = float(np.mean(delta[idx])) if idx else float("nan")
    return scores


def top_gene_rows(prediction_id: str, meta: dict[str, object], delta: np.ndarray, gene_names: np.ndarray, n: int = 100) -> list[dict[str, object]]:
    rows = []
    up = np.argsort(delta)[-n:][::-1]
    down = np.argsort(delta)[:n]
    for direction, idxs in [("up", up), ("down", down)]:
        for rank, gene_idx in enumerate(idxs, start=1):
            rows.append(
                {
                    "prediction_id": prediction_id,
                    "direction": direction,
                    "rank": rank,
                    "gene": gene_names[gene_idx],
                    "delta": float(delta[gene_idx]),
                    **meta,
                }
            )
    return rows


def observed_treatment_class(text: object) -> str:
    classes = {drug_target_class(token) for token in re.split(r"[/,; ]+", str(text)) if token}
    classes.discard("other")
    if not classes:
        return "other"
    for klass in ["EGFR_TKI", "ALK_ROS1_TKI", "BRAF_MEK", "KRAS_G12C", "MET_TKI", "RET_TKI", "ERBB2_EGFR_TKI", "multikinase", "other_kinase"]:
        if klass in classes:
            return klass
    return sorted(classes)[0]


def evaluate_observed(tissue, pred_df: pd.DataFrame, delta: np.ndarray, gene_names: np.ndarray, args) -> pd.DataFrame:
    if pred_df.empty:
        return pd.DataFrame()
    obs = tissue.obs.copy()
    counts = tissue.layers["counts"] if "counts" in tissue.layers else tissue.X
    log_counts = np.log1p(dense(counts)).astype(np.float32)
    obs["observed_treatment_class"] = obs.get("targeted_rx_exposed", pd.Series("", index=obs.index)).map(observed_treatment_class)
    malignant = obs["is_malignant"].astype(bool)
    rows = []

    def add_metric(scope: str, row_idx: int, row: pd.Series, tn_mask: pd.Series, tx_mask: pd.Series):
        if int(tn_mask.sum()) < args.min_eval_cells or int(tx_mask.sum()) < args.min_eval_cells:
            return
        tn_idx = np.where(tn_mask.values)[0]
        tx_idx = np.where(tx_mask.values)[0]
        observed_delta = log_counts[tx_idx].mean(axis=0) - log_counts[tn_idx].mean(axis=0)
        predicted_delta = delta[row_idx]
        top_pred = set(np.argsort(predicted_delta)[-100:])
        top_obs = set(np.argsort(observed_delta)[-100:])
        bottom_pred = set(np.argsort(predicted_delta)[:100])
        bottom_obs = set(np.argsort(observed_delta)[:100])
        rows.append(
            {
                "validation_scope": scope,
                "prediction_id": row["prediction_id"],
                "patient_id": row["patient_id"],
                "primary_driver_gene": row["primary_driver_gene"],
                "driver_variant": row["driver_variant"],
                "cell_type_clean": row["cell_type_clean"],
                "cell_state_clean": row["cell_state_clean"],
                "drug": row["drug"],
                "drug_target_class": row["drug_target_class"],
                "driver_matched_drug": row["driver_matched_drug"],
                "observed_treatment": ";".join(sorted(set(obs.loc[tx_mask, "targeted_rx_exposed"].astype(str)))),
                "n_tn_cells": int(tn_mask.sum()),
                "n_tx_cells": int(tx_mask.sum()),
                "pearson_delta": safe_pearson(predicted_delta, observed_delta),
                "cosine_delta": safe_cosine(predicted_delta, observed_delta),
                "top100_up_overlap": len(top_pred & top_obs) / 100.0,
                "top100_down_overlap": len(bottom_pred & bottom_obs) / 100.0,
                "pred_delta_l2": float(np.linalg.norm(predicted_delta)),
                "observed_delta_l2": float(np.linalg.norm(observed_delta)),
                "observed_top_up_genes": ";".join(gene_names[np.argsort(observed_delta)[-10:][::-1]]),
                "observed_top_down_genes": ";".join(gene_names[np.argsort(observed_delta)[:10]]),
            }
        )

    for i, row in pred_df.iterrows():
        token = normalized_token(row["drug"])
        base = malignant & obs["cell_state_clean"].astype(str).eq(str(row["cell_state_clean"]))
        tn_strict = base & obs["patient_id"].astype(str).eq(str(row["patient_id"])) & obs["treatment_state"].eq("TN")
        treated_text = obs.get("targeted_rx_exposed", pd.Series("", index=obs.index)).astype(str).str.lower()
        tx_strict = (
            base
            & obs["patient_id"].astype(str).eq(str(row["patient_id"]))
            & obs["treatment_state"].isin(["TX", "RD", "PD"])
            & treated_text.str.replace(r"[^a-z0-9]+", "", regex=True).str.contains(token, regex=False, na=False)
        )
        add_metric("strict_patient_state_drug", i, row, tn_strict, tx_strict)

        tn_pooled = (
            base
            & obs["primary_driver_gene"].astype(str).eq(str(row["primary_driver_gene"]))
            & obs["treatment_state"].eq("TN")
        )
        tx_pooled = (
            base
            & obs["primary_driver_gene"].astype(str).eq(str(row["primary_driver_gene"]))
            & obs["treatment_state"].isin(["TX", "RD", "PD"])
            & obs["observed_treatment_class"].astype(str).eq(str(row["drug_target_class"]))
        )
        add_metric("pooled_driver_state_class", i, row, tn_pooled, tx_pooled)
    return pd.DataFrame(rows)


def driver_match_summary(pred_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    if pred_df.empty:
        return pd.DataFrame()
    for key, sub in pred_df.groupby(["primary_driver_gene", "cell_state_clean"], observed=True):
        matched = sub[sub["driver_matched_drug"].astype(bool)]
        unmatched = sub[~sub["driver_matched_drug"].astype(bool)]
        rows.append(
            {
                "primary_driver_gene": key[0],
                "cell_state_clean": key[1],
                "n_predictions": int(len(sub)),
                "n_matched": int(len(matched)),
                "matched_mean_rank": float(matched["within_state_rank"].mean()) if len(matched) else float("nan"),
                "unmatched_mean_rank": float(unmatched["within_state_rank"].mean()) if len(unmatched) else float("nan"),
                "matched_mean_score": float(matched["response_score"].mean()) if len(matched) else float("nan"),
                "unmatched_mean_score": float(unmatched["response_score"].mean()) if len(unmatched) else float("nan"),
            }
        )
    return pd.DataFrame(rows)


def write_outputs(combined, tissue, args) -> None:
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    mask = combined.obs["is_tissue_inference"].astype(bool).values
    infer = combined[mask]
    pred = np.log1p(np.asarray(infer.obsm["CPA_pred"]))
    base = np.log1p(dense(infer.X))
    delta = pred - base
    gene_names = np.asarray(infer.var["gene_symbol"].astype(str) if "gene_symbol" in infer.var else infer.var_names)

    pred_rows = []
    gene_rows = []
    for i, (_, row) in enumerate(infer.obs.iterrows()):
        d = delta[i]
        prediction_id = f"P{i:06d}"
        top_up = gene_names[np.argsort(d)[-10:][::-1]]
        top_down = gene_names[np.argsort(d)[:10]]
        meta = {
            "patient_id": row.get("patient_id", ""),
            "primary_driver_gene": row.get("primary_driver_gene", ""),
            "driver_variant": row.get("driver_variant", ""),
            "active_driver_genes": row.get("active_driver_genes", ""),
            "cell_type_clean": row.get("cell_type_clean", ""),
            "cell_state_clean": row.get("cell_state_clean", ""),
            "drug": row["drug"],
            "drug_target_class": row.get("drug_target_class", ""),
            "driver_matched_drug": as_bool(row.get("driver_matched_drug", False)),
        }
        pred_row = {
            "prediction_id": prediction_id,
            "delta_row": i,
            **meta,
            "drug_tier": row.get("drug_tier", ""),
            "n_tn_cells": int(row.get("n_tn_cells", 0)),
            "prediction_support": row.get("prediction_support", ""),
            "pred_delta_l2": float(np.linalg.norm(d)),
            "pred_delta_mean_abs": float(np.mean(np.abs(d))),
            "top_up_genes": ";".join(top_up),
            "top_down_genes": ";".join(top_down),
            **program_scores(d, gene_names),
        }
        pred_rows.append(pred_row)
        gene_rows.extend(top_gene_rows(prediction_id, meta, d, gene_names, n=100))

    pred_df = pd.DataFrame(pred_rows)
    delta_order = np.arange(len(delta), dtype=int)
    if not pred_df.empty:
        pred_df["response_score"] = pred_df["pred_delta_l2"]
        pred_df = pred_df.sort_values(["patient_id", "cell_state_clean", "response_score"], ascending=[True, True, False]).reset_index(drop=True)
        delta_order = pred_df["delta_row"].astype(int).to_numpy()
        pred_df["within_state_rank"] = (
            pred_df.groupby(["patient_id", "primary_driver_gene", "driver_variant", "cell_state_clean"], observed=True).cumcount() + 1
        )
    gene_df = pd.DataFrame(gene_rows)
    eval_df = evaluate_observed(tissue, pred_df, delta[delta_order] if not pred_df.empty else delta, gene_names, args)
    match_df = driver_match_summary(pred_df)
    support = (
        tissue.obs[tissue.obs["tissue_role_v2"].eq("train_control")]
        .groupby(["patient_id", "primary_driver_gene", "driver_variant", "cell_type_clean", "cell_state_clean", "prediction_support"], observed=True)
        .size()
        .reset_index(name="n_tn_cells")
        .sort_values("n_tn_cells", ascending=False)
    )

    pred_path = outdir / "celltype_driver_predictions.csv"
    gene_path = outdir / "celltype_driver_gene_deltas_top.csv.gz"
    npz_path = outdir / "celltype_driver_deltaX.npz"
    eval_path = outdir / "celltype_driver_observed_validation.csv"
    match_path = outdir / "driver_matched_rank_summary.csv"
    support_path = outdir / "celltype_driver_support.csv"
    report_path = outdir / "TISSUE_MAYNARD_CELLTYPE_DRIVER_REPORT.md"

    pred_df.to_csv(pred_path, index=False)
    gene_df.to_csv(gene_path, index=False, compression="gzip")
    eval_df.to_csv(eval_path, index=False)
    match_df.to_csv(match_path, index=False)
    support.to_csv(support_path, index=False)
    np.savez_compressed(
        npz_path,
        deltaX=delta[delta_order].astype(np.float32),
        obs=pred_df.astype(str).to_numpy(dtype=str),
        obs_columns=np.asarray(pred_df.columns, dtype=str),
        genes=gene_names,
    )
    write_report(report_path, pred_df, gene_df, eval_df, match_df, support, args)
    for path in [pred_path, gene_path, npz_path, eval_path, match_path, support_path, report_path]:
        print(f"wrote {path}")


def write_report(path, pred_df, gene_df, eval_df, match_df, support, args) -> None:
    history_path = args.model_dir / "history.csv"
    valid_history = pd.DataFrame()
    if history_path.exists():
        hist = pd.read_csv(history_path)
        if "mode" in hist:
            valid_history = hist[hist["mode"].eq("valid")].copy()
    report = [
        "# Maynard V2 cell-type/driver drug-response report",
        "",
        "- Run status: completed V2 cell-state/driver prediction export.",
        f"- Predictions: {len(pred_df):,}",
        f"- Top gene-delta rows: {len(gene_df):,}",
        f"- Patients: {pred_df['patient_id'].nunique() if not pred_df.empty else 0}",
        f"- Primary drivers: {pred_df['primary_driver_gene'].nunique() if not pred_df.empty else 0}",
        f"- Malignant cell states: {pred_df['cell_state_clean'].nunique() if not pred_df.empty else 0}",
        f"- Drugs: {pred_df['drug'].nunique() if not pred_df.empty else 0}",
        f"- Strict/pooled observed validation rows: {len(eval_df):,}",
        f"- Prediction CSV: `{display_path(args.outdir / 'celltype_driver_predictions.csv')}`",
        f"- Top gene-delta CSV: `{display_path(args.outdir / 'celltype_driver_gene_deltas_top.csv.gz')}`",
        f"- Delta matrix: `{display_path(args.outdir / 'celltype_driver_deltaX.npz')}`",
        f"- Observed validation CSV: `{display_path(args.outdir / 'celltype_driver_observed_validation.csv')}`",
        f"- Driver-match summary CSV: `{display_path(args.outdir / 'driver_matched_rank_summary.csv')}`",
        f"- Baseline support CSV: `{display_path(args.outdir / 'celltype_driver_support.csv')}`",
        f"- Model: `{display_path(args.model_dir / 'model.pt')}`",
        f"- History: `{display_path(history_path)}`",
        "",
        "V2 uses strict clinical driver parsing from `genetic_hormonal_features`; treatment labels are used only for observed validation.",
    ]
    if not valid_history.empty:
        best = valid_history.loc[valid_history["r2_mean"].idxmax()]
        final = valid_history.iloc[-1]
        report.extend(
            [
                "",
                "## Training",
                "",
                f"- Best validation checkpoint: epoch {int(best['epoch'])}, `val_r2_mean={best['r2_mean']:.6f}`.",
                f"- Final validation checkpoint: epoch {int(final['epoch'])}, `val_r2_mean={final['r2_mean']:.6f}`, `disnt_basal={final['disnt_basal']:.6f}`.",
            ]
        )
    if not support.empty:
        eligible_support = support[support["n_tn_cells"] >= args.min_predict_cells]
        report.extend(
            [
                "",
                "## Baseline support",
                "",
                f"- TN malignant support groups: {len(support):,} total; {len(eligible_support):,} eligible for prediction at min_predict_cells={args.min_predict_cells}.",
                f"- Low-support eligible prediction groups: {int(support['prediction_support'].eq('low_support').sum())}.",
                f"- Median TN cells among eligible prediction groups: {eligible_support['n_tn_cells'].median():.1f}.",
            ]
        )
    if not pred_df.empty:
        matched = pred_df[pred_df["driver_matched_drug"].astype(bool)]
        report.extend(
            [
                "",
                "## Driver-matched drug checks",
                "",
                f"- Driver-matched prediction rows: {len(matched):,}.",
                f"- Median driver-matched rank: {matched['within_state_rank'].median():.2f}" if len(matched) else "- Median driver-matched rank: NA.",
            ]
        )
        top = pred_df.groupby(["primary_driver_gene", "drug", "drug_target_class"], observed=True)["response_score"].mean().sort_values(ascending=False).head(12)
        report.extend(["", "Top driver-drug mean response scores:", "", "| Driver | Drug | Class | Mean score |", "|---|---|---|---:|"])
        for (driver, drug, klass), score in top.items():
            report.append(f"| {driver} | {drug} | {klass} | {score:.4f} |")
    if not eval_df.empty:
        report.extend(["", "## Observed TX validation", ""])
        for scope, sub in eval_df.groupby("validation_scope", observed=True):
            report.append(
                f"- {scope}: n={len(sub):,}, median Pearson={sub['pearson_delta'].median():.3f}, median cosine={sub['cosine_delta'].median():.3f}, median top100-up overlap={sub['top100_up_overlap'].median():.3f}."
            )
    else:
        report.extend(["", "## Observed TX validation", "", "- No matched observed TX validation rows passed the minimum-cell filters."])
    path.write_text("\n".join(report), encoding="utf-8")


def main() -> None:
    args = parse_args()
    if args.smoke:
        args.epochs = min(args.epochs, 3)
        args.batch_size = min(args.batch_size, 256)
        args.max_prediction_groups = args.max_prediction_groups or 2
        args.max_drugs = args.max_drugs or 3
        if args.max_sciplex_cells == 0 or args.max_sciplex_cells > 2000:
            args.max_sciplex_cells = 2000

    t0 = time.time()
    tahoe = prepare_tahoe(args.tahoe, args.min_control_cells, args.valid_fraction)
    tissue = sc.read_h5ad(args.tissue)
    sciplex = None if args.no_sciplex else prepare_sciplex(args.sciplex, args.max_sciplex_cells, seed=0)
    panel = load_drug_panel(tahoe, sciplex, args)
    tissue_train, tissue_infer = tissue_train_and_inference(tissue, panel, args)
    parts = [tahoe]
    if sciplex is not None:
        parts.append(sciplex)
    parts.extend([tissue_train, tissue_infer])
    combined = combine_adata(parts)
    leakage = int((~tissue_train.obs["treatment_state"].eq("TN")).sum())
    if leakage:
        raise RuntimeError(f"Leakage check failed: {leakage} non-TN tissue cells in training")

    summary = {
        "tahoe_cells": int(tahoe.n_obs),
        "sciplex_cells": int(sciplex.n_obs) if sciplex is not None else 0,
        "tissue_train_control_cells": int(tissue_train.n_obs),
        "tissue_inference_rows": int(tissue_infer.n_obs),
        "combined_shape": [int(combined.n_obs), int(combined.n_vars)],
        "drug_panel": panel[["drug", "drug_tier", "drug_target_class"]].to_dict(orient="records"),
        "splits": combined.obs["split"].value_counts().to_dict(),
        "contexts": int(combined.obs["context_id"].nunique()),
        "cell_state_contexts": int(combined.obs["cell_state_context"].nunique()),
        "leakage_non_tn_train_cells": leakage,
    }
    print(json.dumps(summary, indent=2))
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "tissue_v2_run_manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    if args.dry_run:
        return

    train_model(combined, list(tissue.uns["mutation_feature_names_v2"]), args)
    write_outputs(combined, tissue, args)
    print(f"=== DONE {(time.time() - t0) / 60:.1f} min ===")


if __name__ == "__main__":
    main()
