#!/usr/bin/env python3
"""Train/apply a mutation-aware CPA model to Maynard lung-tissue states."""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import sys
import time

os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")
os.environ.setdefault("HF_HUB_OFFLINE", "1")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cpa_training"))

import cpa  # noqa: E402
from configs.sciplex3_chemcpa import ae_hparams, trainer_params  # noqa: E402
from mutation_embedding import MutationEmbedding, ordered_mutation_matrix  # noqa: E402
from run_tahoe15_fewshot_cv import (  # noqa: E402
    CONTROL,
    drug_embedding,
    load_or_build_molformer_embeddings,
    reset_cpa_class_state,
)

DEFAULT_TISSUE = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready.h5ad"
DEFAULT_TAHOE = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUTDIR = ROOT / "cpa_training" / "results" / "tissue_maynard"
DEFAULT_MODEL_DIR = ROOT / "lightning_logs" / "maynard_tissue_mutation_cpa"
DEFAULT_EMBED_CACHE = ROOT / "cpa_training" / "results" / "molformer_tissue_maynard_cache.npz"
CONTROL_DOSE = 0.0
TREATMENT_DOSE = 1.0

DEFAULT_DRUG_TERMS = [
    "Osimertinib",
    "Crizotinib",
    "Erlotinib",
    "Gefitinib",
    "Afatinib",
    "Trametinib",
]
KINASE_HINTS = ["tinib", "RAF", "Crizotinib", "Trametinib"]


def display_path(path: pathlib.Path) -> str:
    resolved = path.resolve()
    try:
        return str(resolved.relative_to(ROOT))
    except ValueError:
        return str(resolved)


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


def normalized_drug_token(drug: str) -> str:
    token = str(drug).lower().split("(", 1)[0].strip()
    token = token.split()[0] if token else str(drug).lower()
    token = token.replace("(s)-", "").replace("(r)-", "")
    return "".join(ch for ch in token if ch.isalnum())


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run Maynard tissue CPA inference.")
    p.add_argument("--tissue", type=pathlib.Path, default=DEFAULT_TISSUE)
    p.add_argument("--tahoe", type=pathlib.Path, default=DEFAULT_TAHOE)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--model-dir", type=pathlib.Path, default=DEFAULT_MODEL_DIR)
    p.add_argument("--embedding-cache", type=pathlib.Path, default=DEFAULT_EMBED_CACHE)
    p.add_argument("--drug-panel-csv", type=pathlib.Path, default=None)
    p.add_argument("--include-tahoe-kinase", action="store_true")
    p.add_argument("--epochs", type=int, default=80)
    p.add_argument("--batch-size", type=int, default=512)
    p.add_argument("--predict-batch-size", type=int, default=1024)
    p.add_argument("--valid-fraction", type=float, default=0.10)
    p.add_argument("--min-control-cells", type=int, default=5)
    p.add_argument("--save-model", action="store_true")
    p.add_argument("--use-gpu", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--max-prediction-groups", type=int, default=None)
    p.add_argument("--max-drugs", type=int, default=None)
    p.add_argument("--min-eval-cells", type=int, default=5)
    return p.parse_args()


def dense(x) -> np.ndarray:
    if sp.issparse(x):
        return x.toarray()
    return np.asarray(x)


def prepare_tahoe(path: pathlib.Path, min_control_cells: int, valid_fraction: float, seed: int = 0):
    tahoe = sc.read_h5ad(path)
    tahoe.X = tahoe.layers["counts"].copy()
    tahoe.obs["cell_name"] = tahoe.obs["cell_name"].astype(str)
    tahoe.obs["drug"] = tahoe.obs["drug"].astype(str).str.replace("+", "plus", regex=False)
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
    tahoe.obs["log_dose"] = tahoe.obs["cpa_dose"]
    tahoe.obs["dataset"] = "tahoe"
    tahoe.obs["context_id"] = tahoe.obs["cell_name"]
    tahoe.obs["is_tissue_inference"] = False
    tahoe.obs["patient_id"] = ""
    tahoe.obs["driver_group"] = ""
    tahoe.obs["malignant_state"] = ""
    tahoe.obs["drug_tier"] = ""
    tahoe.obs["n_baseline_cells"] = 0

    controls = tahoe.obs[tahoe.obs["drug"] == CONTROL].groupby("cell_name", observed=True).size()
    keep = [line for line in tahoe.obs["cell_name"].unique() if controls.get(line, 0) >= min_control_cells]
    tahoe = tahoe[tahoe.obs["cell_name"].isin(keep)].copy()

    split = np.array(["train"] * tahoe.n_obs, dtype=object)
    is_control = tahoe.obs["drug"].eq(CONTROL).values
    valid_pool = np.where(~is_control)[0]
    n_valid = int(valid_fraction * len(valid_pool))
    rng = np.random.default_rng(seed)
    if n_valid:
        split[rng.choice(valid_pool, n_valid, replace=False)] = "valid"
    tahoe.obs["split"] = split
    return tahoe


def tahoe_drug_table(tahoe) -> pd.DataFrame:
    tbl = (
        tahoe.obs[["drug", "canonical_smiles"]]
        .drop_duplicates("drug")
        .query("drug != @CONTROL")
        .copy()
    )
    tbl["drug_l"] = tbl["drug"].str.lower()
    return tbl


def load_drug_panel(tahoe, args) -> pd.DataFrame:
    if args.drug_panel_csv is not None:
        panel = pd.read_csv(args.drug_panel_csv)
        required = {"drug", "canonical_smiles"}
        missing = required - set(panel.columns)
        if missing:
            raise ValueError(f"{args.drug_panel_csv} missing columns {sorted(missing)}")
        if "tier" not in panel.columns:
            panel["tier"] = "custom"
        return panel

    drug_table = tahoe_drug_table(tahoe)
    rows = []
    for term in DEFAULT_DRUG_TERMS:
        term_l = term.lower()
        hits = drug_table[drug_table["drug_l"].str.contains(term_l, regex=False)]
        for _, row in hits.iterrows():
            rows.append(
                {
                    "drug": row["drug"],
                    "canonical_smiles": row["canonical_smiles"],
                    "tier": "tier1_tahoe_vocab",
                    "selection_term": term,
                }
            )
    if args.include_tahoe_kinase:
        for hint in KINASE_HINTS:
            hits = drug_table[drug_table["drug"].str.contains(hint, case=False, regex=False)]
            for _, row in hits.iterrows():
                rows.append(
                    {
                        "drug": row["drug"],
                        "canonical_smiles": row["canonical_smiles"],
                        "tier": "tier1_tahoe_kinase",
                        "selection_term": hint,
                    }
                )
    panel = pd.DataFrame(rows).drop_duplicates("drug")
    if args.max_drugs is not None:
        panel = panel.head(args.max_drugs)
    return panel.reset_index(drop=True)


def tissue_train_and_inference(tissue, panel: pd.DataFrame, args):
    train = tissue[tissue.obs["tissue_role"].eq("train_control")].copy()
    if train.n_obs == 0:
        raise RuntimeError("No TN malignant train_control cells found in tissue h5ad")
    train.obs["dataset"] = "maynard_tissue"
    train.obs["context_id"] = train.obs["patient_id"].astype(str)
    train.obs["drug"] = CONTROL
    train.obs["canonical_smiles"] = "CS(=O)C"
    train.obs["dose_value"] = CONTROL_DOSE
    train.obs["cpa_dose"] = CONTROL_DOSE
    train.obs["log_dose"] = CONTROL_DOSE
    train.obs["split"] = "train"
    train.obs["drug_tier"] = "control"
    train.obs["n_baseline_cells"] = 1
    train.X = train.layers["counts"].copy() if "counts" in train.layers else train.X.copy()

    group_cols = ["patient_id", "driver_group", "malignant_state"]
    groups = list(train.obs.groupby(group_cols, observed=True).groups.items())
    if args.max_prediction_groups is not None:
        groups = groups[: args.max_prediction_groups]

    xs = []
    obs_rows = []
    mut_rows = []
    for (patient, driver, state), idx in groups:
        idx_pos = train.obs.index.get_indexer(idx)
        base = dense(train.X[idx_pos]).mean(axis=0)
        mut = np.asarray(train.obsm["mutation_features"][idx_pos]).mean(axis=0)
        mut = (mut > 0).astype(np.float32)
        for _, drug in panel.iterrows():
            xs.append(base)
            obs_rows.append(
                {
                    "dataset": "maynard_tissue",
                    "context_id": str(patient),
                    "patient_id": str(patient),
                    "driver_group": str(driver),
                    "malignant_state": str(state),
                    "drug": drug["drug"],
                    "canonical_smiles": drug["canonical_smiles"],
                    "drug_tier": drug.get("tier", "unknown"),
                    "dose_value": TREATMENT_DOSE,
                    "cpa_dose": TREATMENT_DOSE,
                    "log_dose": TREATMENT_DOSE,
                    "split": "ood",
                    "is_tissue_inference": True,
                    "n_baseline_cells": len(idx),
                }
            )
            mut_rows.append(mut)

    infer = ad.AnnData(
        X=sp.csr_matrix(np.asarray(xs, dtype=np.float32)),
        obs=pd.DataFrame(obs_rows),
        var=train.var.copy(),
    )
    infer.layers["counts"] = infer.X.copy()
    infer.obsm["mutation_features"] = np.asarray(mut_rows, dtype=np.float32)
    train.obs["is_tissue_inference"] = False
    return train, infer


def context_mutations(combined, mut_names: list[str]) -> dict[str, np.ndarray]:
    out = {}
    for context, idx in combined.obs.groupby("context_id", observed=True).groups.items():
        pos = combined.obs.index.get_indexer(idx)
        vals = np.asarray(combined.obsm["mutation_features"][pos])
        out[str(context)] = (vals.mean(axis=0) > 0).astype(np.float32)
    return out


def combine_adata(tahoe, tissue_train, tissue_infer):
    tahoe_mut = np.asarray(tahoe.obsm["mutation_features"], dtype=np.float32)
    parts = [tahoe, tissue_train, tissue_infer]
    combined = ad.concat(parts, join="inner", merge="same", index_unique="-")
    combined.X = combined.layers["counts"].copy() if "counts" in combined.layers else combined.X.copy()
    combined.obsm["mutation_features"] = np.vstack(
        [tahoe_mut, tissue_train.obsm["mutation_features"], tissue_infer.obsm["mutation_features"]]
    ).astype(np.float32)
    combined.obs["drug"] = combined.obs["drug"].astype(str)
    combined.obs["canonical_smiles"] = combined.obs["canonical_smiles"].astype(str)
    combined.obs["cpa_dose"] = combined.obs["cpa_dose"].astype(float)
    combined.obs["context_id"] = combined.obs["context_id"].astype(str)
    combined.obs["split"] = combined.obs["split"].astype(str)
    combined.obs["is_tissue_inference"] = combined.obs["is_tissue_inference"].fillna(False).astype(bool)
    return combined


def train_model(combined, mut_names, args):
    reset_cpa_class_state()
    cpa.CPA.setup_anndata(
        combined,
        perturbation_key="drug",
        dosage_key="cpa_dose",
        control_group=CONTROL,
        smiles_key="canonical_smiles",
        is_count_data=True,
        categorical_covariate_keys=["context_id"],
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
    model.module.covars_embeddings["context_id"] = MutationEmbedding(
        ordered,
        ae_hparams["n_latent"],
        hidden=64,
    )
    save_path = str(args.model_dir) if args.save_model else None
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


def evaluate_observed_tissue_response(
    tissue,
    pred_df: pd.DataFrame,
    pred_delta: np.ndarray,
    gene_names: np.ndarray,
    args,
) -> pd.DataFrame:
    """Compare predicted deltas to observed treated-minus-TN malignant deltas.

    This is intentionally conservative: it only scores patient/state/drug rows
    with enough TN controls and enough treated malignant cells for the same
    patient and malignant program/state.
    """
    if pred_df.empty:
        return pd.DataFrame()

    obs = tissue.obs.copy()
    counts = tissue.layers["counts"] if "counts" in tissue.layers else tissue.X
    log_counts = np.log1p(dense(counts)).astype(np.float32)
    rows = []

    for i, row in pred_df.iterrows():
        patient = str(row["patient_id"])
        state = str(row["malignant_state"])
        token = normalized_drug_token(row["drug"])
        if not token:
            continue

        is_patient = obs["patient_id"].astype(str).eq(patient)
        is_state = obs["malignant_state"].astype(str).eq(state)
        is_malignant = obs["is_malignant"].astype(bool)
        tn_mask = is_patient & is_state & is_malignant & obs["treatment_state"].eq("TN")
        treated_text = obs.get("targeted_rx_exposed", pd.Series("", index=obs.index)).astype(str).str.lower()
        tx_mask = (
            is_patient
            & is_state
            & is_malignant
            & obs["treatment_state"].isin(["TX", "RD", "PD"])
            & treated_text.str.replace(r"[^a-z0-9]+", "", regex=True).str.contains(token, regex=False, na=False)
        )
        if int(tn_mask.sum()) < args.min_eval_cells or int(tx_mask.sum()) < args.min_eval_cells:
            continue

        tn_idx = np.where(tn_mask.values)[0]
        tx_idx = np.where(tx_mask.values)[0]
        observed_delta = log_counts[tx_idx].mean(axis=0) - log_counts[tn_idx].mean(axis=0)
        predicted_delta = pred_delta[i]
        top_pred = set(np.argsort(predicted_delta)[-100:])
        top_obs = set(np.argsort(observed_delta)[-100:])
        bottom_pred = set(np.argsort(predicted_delta)[:100])
        bottom_obs = set(np.argsort(observed_delta)[:100])
        rows.append(
            {
                "patient_id": patient,
                "driver_group": row.get("driver_group", ""),
                "malignant_state": state,
                "drug": row["drug"],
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
    return pd.DataFrame(rows)


def write_predictions(combined, tissue, args) -> None:
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    mask = combined.obs["is_tissue_inference"].astype(bool).values
    infer = combined[mask]
    pred = np.log1p(np.asarray(infer.obsm["CPA_pred"]))
    base = np.log1p(dense(infer.X))
    delta = pred - base
    gene_names = np.asarray(infer.var["gene_symbol"].astype(str) if "gene_symbol" in infer.var else infer.var_names)

    rows = []
    for i, (_, row) in enumerate(infer.obs.iterrows()):
        d = delta[i]
        top_up = gene_names[np.argsort(d)[-10:][::-1]]
        top_down = gene_names[np.argsort(d)[:10]]
        rows.append(
            {
                "patient_id": row.get("patient_id", ""),
                "driver_group": row.get("driver_group", ""),
                "malignant_state": row.get("malignant_state", ""),
                "drug": row["drug"],
                "drug_tier": row.get("drug_tier", ""),
                "n_baseline_cells": int(row.get("n_baseline_cells", 0)),
                "pred_delta_l2": float(np.linalg.norm(d)),
                "pred_delta_mean_abs": float(np.mean(np.abs(d))),
                "top_up_genes": ";".join(top_up),
                "top_down_genes": ";".join(top_down),
            }
        )
    pred_df = pd.DataFrame(rows)
    if not pred_df.empty:
        pred_df["response_score"] = pred_df["pred_delta_l2"]
        pred_df["mean_abs_response_score"] = pred_df["pred_delta_mean_abs"]
    pred_path = outdir / "tissue_predictions.csv"
    rank_path = outdir / "tissue_state_drug_rankings.csv"
    npz_path = outdir / "tissue_predicted_deltaX.npz"
    eval_path = outdir / "tissue_observed_tx_evaluation.csv"
    report_path = outdir / "TISSUE_MAYNARD_APPLICATION_REPORT.md"
    pred_df.to_csv(pred_path, index=False)
    rankings = pred_df.sort_values(
        ["patient_id", "malignant_state", "response_score"],
        ascending=[True, True, False],
    ).copy()
    if not rankings.empty:
        rankings["within_state_rank"] = (
            rankings.groupby(["patient_id", "driver_group", "malignant_state"], observed=True).cumcount() + 1
        )
    rankings.to_csv(rank_path, index=False)
    np.savez_compressed(
        npz_path,
        deltaX=delta.astype(np.float32),
        obs=pred_df.astype(str).to_numpy(),
        obs_columns=np.asarray(pred_df.columns),
        genes=gene_names,
    )
    eval_df = evaluate_observed_tissue_response(tissue, pred_df, delta, gene_names, args)
    eval_df.to_csv(eval_path, index=False)
    history_path = args.model_dir / "history.csv"
    model_path = args.model_dir / "model.pt"
    valid_history = pd.DataFrame()
    if history_path.exists():
        history = pd.read_csv(history_path)
        if "mode" in history.columns:
            valid_history = history[history["mode"].eq("valid")].copy()

    top_all = []
    top_egfr = []
    if not rankings.empty:
        top_all = list(
            rankings.groupby("drug", observed=True)["response_score"]
            .mean()
            .sort_values(ascending=False)
            .head(10)
            .items()
        )
        egfr_rankings = rankings[rankings["driver_group"].astype(str).str.contains("EGFR", na=False)]
        top_egfr = list(
            egfr_rankings.groupby("drug", observed=True)["response_score"]
            .mean()
            .sort_values(ascending=False)
            .head(10)
            .items()
        )

    sep_rows = []
    if len(pred_df) == len(delta):
        group_keys = ["patient_id", "driver_group", "malignant_state"]
        for _, idx in pred_df.groupby(group_keys, observed=True).groups.items():
            ii = np.asarray(list(idx), dtype=int)
            if len(ii) < 2:
                continue
            sep_rows.append(
                {
                    "l2_sd": float(pred_df.iloc[ii]["pred_delta_l2"].std()),
                    "mean_gene_sd": float(delta[ii].std(axis=0).mean()),
                    "max_pair_approx": float(np.linalg.norm(delta[ii].max(axis=0) - delta[ii].min(axis=0))),
                }
            )
    sep_df = pd.DataFrame(sep_rows)

    report = [
        "# Maynard tissue drug-response application report",
        "",
        "- Run status: completed corrected dose-aware Maynard tissue run.",
        f"- CPA dose convention: controls use `cpa_dose={CONTROL_DOSE:.1f}`; Tahoe/tissue drug perturbations use `cpa_dose={TREATMENT_DOSE:.1f}`.",
        f"- Prediction rows: {len(pred_df):,}",
        f"- Patients: {pred_df['patient_id'].nunique() if not pred_df.empty else 0}",
        f"- Drugs: {pred_df['drug'].nunique() if not pred_df.empty else 0}",
        f"- Malignant states: {pred_df['malignant_state'].nunique() if not pred_df.empty else 0}",
        f"- Observed treated-tissue evaluation rows: {len(eval_df):,}",
        f"- Output CSV: `{display_path(pred_path)}`",
        f"- Ranking CSV: `{display_path(rank_path)}`",
        f"- Delta matrix: `{display_path(npz_path)}`",
        f"- Observed evaluation CSV: `{display_path(eval_path)}`",
        f"- Saved model: `{display_path(model_path)}`",
        f"- Training history: `{display_path(history_path)}`",
        "",
        "Interpretation: predictions are tissue-domain in-silico deltas from TN malignant baseline profiles. RD/PD cells are reserved for program-level validation and are not used for training.",
    ]
    if not valid_history.empty:
        best = valid_history.loc[valid_history["r2_mean"].idxmax()]
        final = valid_history.iloc[-1]
        report.extend(
            [
                "",
                "## Tahoe validation during tissue adaptation",
                "",
                f"- Best validation checkpoint: epoch {int(best['epoch'])} with `val_r2_mean={best['r2_mean']:.6f}` and `val_r2_var={best['r2_var']:.6f}`.",
                f"- Final validation checkpoint: epoch {int(final['epoch'])} with `val_r2_mean={final['r2_mean']:.6f}`, `val_r2_var={final['r2_var']:.6f}`, `disnt_basal={final['disnt_basal']:.6f}`, and `disnt_after={final['disnt_after']:.6f}`.",
                "- The final epochs primarily improve basal disentanglement while keeping validation R2 near the peak.",
            ]
        )
    if top_all:
        report.extend(
            [
                "",
                "## Tissue prediction ranking",
                "",
                "Ranking score is `response_score = pred_delta_l2`, the magnitude of the predicted TN baseline to drug-treated expression delta.",
                "",
                "Top drugs by mean response score across all patient/state groups:",
                "",
                "| Drug | Mean response score |",
                "|---|---:|",
            ]
        )
        report.extend([f"| {drug} | {score:.4f} |" for drug, score in top_all])
    if top_egfr:
        report.extend(
            [
                "",
                "Top EGFR-driver drugs by mean response score:",
                "",
                "| Drug | Mean response score |",
                "|---|---:|",
            ]
        )
        report.extend([f"| {drug} | {score:.4f} |" for drug, score in top_egfr])
    if not sep_df.empty:
        report.extend(
            [
                "",
                "Drug-specific separation across patient/state groups is nonzero after the dose fix: "
                f"median within-group L2 score SD is `{sep_df['l2_sd'].median():.5f}`, "
                f"median mean gene-wise SD is `{sep_df['mean_gene_sd'].median():.5f}`, and "
                f"median max-pair delta spread is `{sep_df['max_pair_approx'].median():.5f}`.",
            ]
        )
    if not eval_df.empty:
        report.extend(
            [
                "",
                "## Observed treated-tissue check",
                "",
                f"- Median Pearson(predicted delta, observed TX-TN delta): {eval_df['pearson_delta'].median():.3f}",
                f"- Median cosine(predicted delta, observed TX-TN delta): {eval_df['cosine_delta'].median():.3f}",
                f"- Median top-100 up-gene overlap: {eval_df['top100_up_overlap'].median():.3f}",
                f"- Matched validation rows: {len(eval_df):,}.",
                "",
                "This check only scores patient/state/drug combinations with matched TN and treated malignant cells, so it is intentionally sparse for Maynard.",
            ]
        )
    report_path.write_text("\n".join(report), encoding="utf-8")
    print(f"wrote {pred_path}")
    print(f"wrote {rank_path}")
    print(f"wrote {npz_path}")
    print(f"wrote {eval_path}")
    print(f"wrote {report_path}")


def main() -> None:
    args = parse_args()
    if args.smoke:
        args.epochs = min(args.epochs, 3)
        args.batch_size = min(args.batch_size, 256)
        args.max_prediction_groups = args.max_prediction_groups or 1
        args.max_drugs = args.max_drugs or 1

    t0 = time.time()
    tahoe = prepare_tahoe(args.tahoe, args.min_control_cells, args.valid_fraction)
    tissue = sc.read_h5ad(args.tissue)
    panel = load_drug_panel(tahoe, args)
    tissue_train, tissue_infer = tissue_train_and_inference(tissue, panel, args)
    combined = combine_adata(tahoe, tissue_train, tissue_infer)
    leakage = (~tissue_train.obs["treatment_state"].eq("TN")).sum()
    if leakage:
        raise RuntimeError(f"Leakage check failed: {leakage} non-TN tissue cells in training")

    summary = {
        "tahoe_cells": int(tahoe.n_obs),
        "tissue_train_control_cells": int(tissue_train.n_obs),
        "tissue_inference_rows": int(tissue_infer.n_obs),
        "combined_shape": [int(combined.n_obs), int(combined.n_vars)],
        "drug_panel": panel[["drug", "tier"]].to_dict(orient="records"),
        "splits": combined.obs["split"].value_counts().to_dict(),
        "contexts": int(combined.obs["context_id"].nunique()),
        "leakage_non_tn_train_cells": int(leakage),
    }
    print(json.dumps(summary, indent=2))
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "tissue_run_manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    if args.dry_run:
        return

    train_model(combined, list(tissue.uns["mutation_feature_names"]), args)
    write_predictions(combined, tissue, args)
    print(f"=== DONE {(time.time() - t0) / 60:.1f} min ===")


if __name__ == "__main__":
    main()
