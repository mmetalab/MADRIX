#!/usr/bin/env python3
"""All-target Tahoe-15 few-shot CV: free cell embedding vs MutationEmbedding.

For each evaluable target line, train chemCPA on:
  - all non-target lines with perturbations,
  - target-line DMSO/control cells only,
and evaluate on held-out target-line drug cells.

The script writes one row per target-line x drug x model. Results are appended
after every completed target/mode pair so long runs can be resumed.
"""

from __future__ import annotations

import argparse
import os
import pathlib
import sys
import time
import warnings
import zlib

os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")
os.environ.setdefault("HF_HUB_OFFLINE", "1")
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn
from sklearn.metrics import r2_score

from madrix.scripts.common.paths import CACHE, LIGHTNING_LOGS, MODELING_OUTPUT, REPO_ROOT

ROOT = REPO_ROOT

import cpa  # noqa: E402
from madrix.scripts.common.mutation_embedding import MutationEmbedding, ordered_mutation_matrix  # noqa: E402
from madrix.scripts.common.tahoe_metadata_utils import attach_tahoe_doses, genotype_matrix_for_lines  # noqa: E402
from madrix.scripts.modeling.configs.sciplex3_chemcpa import ae_hparams as sciplex_ae_hparams  # noqa: E402
from madrix.scripts.modeling.configs.sciplex3_chemcpa import trainer_params as sciplex_trainer_params  # noqa: E402
from madrix.scripts.modeling.configs.tahoe_chemcpa import ae_hparams as tahoe_ae_hparams  # noqa: E402
from madrix.scripts.modeling.configs.tahoe_chemcpa import trainer_params as tahoe_trainer_params  # noqa: E402

CONTROL = "DMSO_TF"
DEFAULT_ADATA = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUTPUT = MODELING_OUTPUT / "tahoe15_fewshot_cv.csv"
DEFAULT_EMBED_CACHE = CACHE / "molformer_tahoe15_cache.npz"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Run all-target Tahoe-15 few-shot free-vs-mutation CV."
    )
    p.add_argument("--adata", type=pathlib.Path, default=DEFAULT_ADATA)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUTPUT)
    p.add_argument("--embedding-cache", type=pathlib.Path, default=DEFAULT_EMBED_CACHE)
    p.add_argument("--targets", default="all", help="'all' or comma-separated cell lines")
    p.add_argument("--modes", default="free,mutation", help="comma-separated: free,mutation")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--epochs", type=int, default=120)
    p.add_argument("--batch-size", type=int, default=512)
    p.add_argument("--predict-batch-size", type=int, default=1024)
    p.add_argument("--valid-fraction", type=float, default=0.10)
    p.add_argument("--min-control-cells", type=int, default=5)
    p.add_argument("--min-drug-cells", type=int, default=5)
    p.add_argument("--min-deg-cells", type=int, default=3)
    p.add_argument("--deg-n-genes", type=int, default=50)
    p.add_argument("--top-n-degs", type=int, default=20)
    p.add_argument("--early-stopping-patience", type=int, default=10)
    p.add_argument("--check-val-every-n-epoch", type=int, default=5)
    p.add_argument("--use-gpu", action="store_true")
    p.add_argument("--save-models", action="store_true")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--smoke", action="store_true", help="fast one-target validation run")
    p.add_argument("--max-targets", type=int, default=None)
    p.add_argument(
        "--trainer-config",
        choices=["sciplex", "tahoe"],
        default="tahoe",
        help="hyperparameter profile (tahoe uses stronger disentanglement)",
    )
    p.add_argument(
        "--genotype-mode",
        choices=["binary30", "tahoe_rich"],
        default="binary30",
        help="mutation feature matrix for MutationEmbedding",
    )
    p.add_argument(
        "--parse-doses",
        action="store_true",
        help="join Tahoe sample_metadata doses from plate+drug when log_dose is constant",
    )
    return p.parse_args()


def split_csv(value: str) -> list[str]:
    return [x.strip() for x in value.split(",") if x.strip()]


def stable_target_seed(seed: int, target: str) -> int:
    return seed + int(zlib.crc32(target.encode("utf-8")) % 100_000)


def dense_matrix(x) -> np.ndarray:
    if hasattr(x, "toarray"):
        return np.asarray(x.toarray())
    if hasattr(x, "todense"):
        return np.asarray(x.todense())
    return np.asarray(x)


def safe_r2(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    ok = np.isfinite(y_true) & np.isfinite(y_pred)
    if ok.sum() < 2 or np.nanstd(y_true[ok]) == 0:
        return float("nan")
    return float(r2_score(y_true[ok], y_pred[ok]))


def safe_pearson(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    ok = np.isfinite(y_true) & np.isfinite(y_pred)
    if ok.sum() < 2 or np.nanstd(y_true[ok]) == 0 or np.nanstd(y_pred[ok]) == 0:
        return float("nan")
    return float(np.corrcoef(y_true[ok], y_pred[ok])[0, 1])


def reset_cpa_class_state() -> None:
    for attr in ["pert_encoder", "pert_smiles_map", "covars_encoder"]:
        if hasattr(cpa.CPA, attr):
            setattr(cpa.CPA, attr, None)


def resolve_training_params(args):
    if args.trainer_config == "tahoe":
        return tahoe_ae_hparams, tahoe_trainer_params
    return sciplex_ae_hparams, sciplex_trainer_params


def prepare_adata(path: pathlib.Path, min_control_cells: int, parse_doses: bool = False):
    t0 = time.time()
    adata = sc.read_h5ad(path)
    adata.X = adata.layers["counts"].copy()
    adata.obs["cell_name"] = adata.obs["cell_name"].astype(str)
    adata.obs["drug"] = adata.obs["drug"].astype(str)
    adata.obs["control"] = (adata.obs["drug"] == CONTROL).astype(int)
    if "log_dose" in adata.obs and float(adata.obs["log_dose"].nunique(dropna=True)) > 1:
        adata.obs["dose_value"] = adata.obs.get("dose_value", adata.obs["log_dose"]).astype(float)
        adata.obs["log_dose"] = adata.obs["log_dose"].astype(float)
    elif parse_doses and {"plate", "drug"}.issubset(adata.obs.columns):
        adata.obs = attach_tahoe_doses(adata.obs)
    else:
        adata.obs["dose_value"] = 1.0
        adata.obs["log_dose"] = 0.0
    adata.obs["canonical_smiles"] = adata.obs["canonical_smiles"].astype(str)
    adata.obs.loc[adata.obs["drug"] == CONTROL, "canonical_smiles"] = "CS(=O)C"

    bad_drugs = (
        adata.obs.groupby("drug")["canonical_smiles"]
        .first()
        .pipe(lambda s: s[(s == "") | s.isna() | (s == "nan")])
        .index.tolist()
    )
    if bad_drugs:
        adata = adata[~adata.obs["drug"].isin(bad_drugs)].copy()

    adata.obs["drug"] = adata.obs["drug"].astype(str).str.replace("+", "plus", regex=False)

    controls = adata.obs[adata.obs["drug"] == CONTROL].groupby("cell_name", observed=True).size()
    eligible = sorted(
        [line for line in adata.obs["cell_name"].unique() if controls.get(line, 0) >= min_control_cells]
    )
    dropped = sorted(set(adata.obs["cell_name"].unique()) - set(eligible))
    adata = adata[adata.obs["cell_name"].isin(eligible)].copy()

    mut_names = list(adata.uns.get("mutation_feature_names", []))
    if "mutation_features" in adata.obsm and len(mut_names):
        mut_table = pd.DataFrame(
            adata.obsm["mutation_features"],
            index=adata.obs["cell_name"].values,
            columns=mut_names,
        )
        mut_by_line = {
            line: values.astype(np.float32)
            for line, values in mut_table.groupby(level=0).first().iterrows()
        }
    else:
        mut_by_line = {}

    print(
        f"data {adata.shape} | eligible lines {len(eligible)} | "
        f"dropped {dropped or 'none'} | {time.time() - t0:.0f}s",
        flush=True,
    )
    return adata, mut_names, mut_by_line, eligible


def select_targets(
    adata,
    eligible_lines: list[str],
    requested: str,
    max_targets: int | None,
    min_drug_cells: int,
) -> list[str]:
    if requested == "all":
        targets = list(eligible_lines)
    else:
        targets = split_csv(requested)
        missing = sorted(set(targets) - set(eligible_lines))
        if missing:
            raise ValueError(f"Requested targets are not evaluable in this dataset: {missing}")

    if max_targets is not None:
        targets = targets[:max_targets]

    counts = adata.obs.groupby(["cell_name", "drug"], observed=True).size()
    evaluable = []
    for target in targets:
        drug_counts = counts.loc[target]
        n_drugs = int(((drug_counts >= min_drug_cells) & (drug_counts.index != CONTROL)).sum())
        if n_drugs > 0:
            evaluable.append(target)
        else:
            print(f"[skip] {target}: no drug conditions with enough cells", flush=True)
    return evaluable


def compute_degs(adata, targets: list[str], min_deg_cells: int, n_genes: int) -> dict[str, list[str]]:
    t0 = time.time()
    degs: dict[str, list[str]] = {}
    for target in targets:
        sub = adata[adata.obs["cell_name"] == target].copy()
        nb = sub.copy()
        sc.pp.normalize_total(nb, target_sum=1e4)
        sc.pp.log1p(nb)
        nb.obs["drug"] = nb.obs["drug"].astype("category")
        counts = nb.obs["drug"].value_counts()
        drugs = counts[(counts >= min_deg_cells) & (counts.index != CONTROL)].index.tolist()
        if not drugs:
            print(f"[deg] {target}: no DEG-eligible drugs", flush=True)
            continue
        nb = nb[nb.obs["drug"].isin([CONTROL] + drugs)].copy()
        nb.obs["drug"] = nb.obs["drug"].cat.remove_unused_categories()
        sc.tl.rank_genes_groups(
            nb,
            groupby="drug",
            reference=CONTROL,
            n_genes=n_genes,
            method="t-test",
        )
        names = nb.uns["rank_genes_groups"]["names"]
        for drug in names.dtype.names:
            degs[f"{target}::{drug}"] = list(names[drug])
        print(f"[deg] {target}: {len(names.dtype.names)} drug signatures", flush=True)
    print(f"DEGs {len(degs)} target-drug signatures | {time.time() - t0:.0f}s", flush=True)
    return degs


def load_or_build_molformer_embeddings(
    adata,
    cache_path: pathlib.Path,
) -> dict[str, np.ndarray]:
    smiles = sorted(adata.obs["canonical_smiles"].unique())
    cache_path.parent.mkdir(parents=True, exist_ok=True)

    if cache_path.exists():
        cached = np.load(cache_path, allow_pickle=False)
        cached_smiles = [str(x) for x in cached["smiles"]]
        cached_vecs = cached["embeddings"].astype(np.float32)
        if set(smiles).issubset(set(cached_smiles)):
            lookup = dict(zip(cached_smiles, cached_vecs))
            print(f"MoLFormer cache hit {cache_path} | {len(smiles)} SMILES", flush=True)
            return {s: lookup[s] for s in smiles}
        print(f"MoLFormer cache missing {len(set(smiles) - set(cached_smiles))} SMILES; rebuilding")

    from transformers import AutoModel, AutoTokenizer

    t0 = time.time()
    tokenizer = AutoTokenizer.from_pretrained("DeepChem/MoLFormer-c3-1.1B", trust_remote_code=True)
    molformer = AutoModel.from_pretrained(
        "DeepChem/MoLFormer-c3-1.1B",
        deterministic_eval=True,
        trust_remote_code=True,
    ).eval()
    vectors: dict[str, np.ndarray] = {}
    with torch.no_grad():
        for i in range(0, len(smiles), 64):
            batch = smiles[i : i + 64]
            encoded = tokenizer(
                batch,
                padding=True,
                truncation=True,
                max_length=128,
                return_tensors="pt",
            )
            output = molformer(**encoded).pooler_output.numpy()
            for smi, vec in zip(batch, output):
                vectors[smi] = vec.astype(np.float32)

    mat = np.stack([vectors[s] for s in smiles]).astype(np.float32)
    np.savez_compressed(cache_path, smiles=np.asarray(smiles, dtype=str), embeddings=mat)
    print(f"MoLFormer built {len(vectors)} embeddings | {time.time() - t0:.0f}s", flush=True)
    return vectors


def drug_embedding(model, smiles_to_vec: dict[str, np.ndarray]) -> nn.Embedding:
    dim = next(iter(smiles_to_vec.values())).shape[0]
    weights = np.zeros((len(model.pert_encoder), dim), dtype=np.float32)
    for drug, idx in model.pert_encoder.items():
        if drug == "<PAD>" or idx == 0:
            continue
        weights[idx] = smiles_to_vec[model.pert_smiles_map[drug]]
    emb = nn.Embedding(len(model.pert_encoder), dim, padding_idx=0)
    emb.weight.data.copy_(torch.tensor(weights))
    emb.weight.requires_grad = False
    return emb


def assign_split(adata, target: str, seed: int, valid_fraction: float) -> dict[str, int]:
    is_target = adata.obs["cell_name"].eq(target).values
    is_control = adata.obs["drug"].eq(CONTROL).values
    split = np.array(["train"] * adata.n_obs, dtype=object)
    split[is_target & ~is_control] = "ood"

    rng = np.random.default_rng(stable_target_seed(seed, target))
    valid_pool = np.where((split == "train") & ~is_control)[0]
    n_valid = int(valid_fraction * len(valid_pool))
    if n_valid > 0:
        split[rng.choice(valid_pool, n_valid, replace=False)] = "valid"

    adata.obs["split"] = split
    return pd.Series(split).value_counts().to_dict()


def build_model(adata, mode: str, smiles_to_vec, mut_by_line, mut_names, ae_hparams, trainer_params_unused=None):
    reset_cpa_class_state()
    cpa.CPA.setup_anndata(
        adata,
        perturbation_key="drug",
        dosage_key="log_dose",
        control_group=CONTROL,
        smiles_key="canonical_smiles",
        is_count_data=True,
        categorical_covariate_keys=["cell_name"],
        deg_uns_key=None,
        max_comb_len=1,
    )
    encoder_probe = cpa.CPA(
        adata=adata,
        split_key="split",
        train_split="train",
        valid_split="valid",
        test_split="ood",
        **ae_hparams,
    )
    model = cpa.CPA(
        adata=adata,
        split_key="split",
        train_split="train",
        valid_split="valid",
        test_split="ood",
        drug_embeddings=drug_embedding(encoder_probe, smiles_to_vec),
        **ae_hparams,
    )
    if mode == "mutation":
        mut_ordered = ordered_mutation_matrix(
            model.covars_encoder["cell_name"],
            mut_by_line,
            len(mut_names),
        )
        model.module.covars_embeddings["cell_name"] = MutationEmbedding(
            mut_ordered,
            ae_hparams["n_latent"],
            hidden=64,
        )
    return model


def train_predict_score(
    base_adata,
    target: str,
    mode: str,
    degs,
    smiles_to_vec,
    mut_by_line,
    mut_names,
    args,
) -> pd.DataFrame:
    adata = base_adata.copy()
    adata.X = adata.layers["counts"].copy()
    split_counts = assign_split(adata, target, args.seed, args.valid_fraction)

    ae_hparams, trainer_params = resolve_training_params(args)
    model = build_model(adata, mode, smiles_to_vec, mut_by_line, mut_names, ae_hparams)
    save_path = False
    if args.save_models:
        save_path = str(LIGHTNING_LOGS / "tahoe15_cv" / target.replace(" ", "_") / mode)

    train_kwargs = dict(
        plan_kwargs=trainer_params,
        max_epochs=args.epochs,
        use_gpu=args.use_gpu,
        batch_size=args.batch_size,
        early_stopping_patience=args.early_stopping_patience,
        check_val_every_n_epoch=args.check_val_every_n_epoch,
        save_path=save_path,
    )
    t0 = time.time()
    model.train(**train_kwargs)
    elapsed_min = (time.time() - t0) / 60.0
    model.predict(adata, batch_size=args.predict_batch_size)
    print(f"[{target} | {mode}] trained {elapsed_min:.1f} min", flush=True)

    return score_predictions(
        adata,
        target=target,
        mode=mode,
        degs=degs,
        split_counts=split_counts,
        elapsed_min=elapsed_min,
        args=args,
    )


def score_predictions(
    adata,
    target: str,
    mode: str,
    degs,
    split_counts,
    elapsed_min: float,
    args,
    cache=None,
) -> pd.DataFrame:
    """Score target-line drugs with sci-Plex-parity metrics (all-gene + DEG × n_top)."""
    rows = []
    var_pos = {gene: i for i, gene in enumerate(adata.var_names)}
    target_adata = adata[adata.obs["cell_name"] == target]
    controls = target_adata[target_adata.obs["drug"] == CONTROL]
    x_control = np.log1p(dense_matrix(controls.layers["counts"]))
    n_source_lines = int(adata.obs.loc[adata.obs["cell_name"] != target, "cell_name"].nunique())
    top_ns = sorted({10, 20, 50, int(args.top_n_degs)})

    from madrix.scripts.common.deg_threshold import threshold_deg_idx
    from madrix.scripts.common.eval_r2 import condition_r2_all_and_deg, log2_fold_change, resolved_log2fc_eps

    ctrl_mask_full = (adata.obs["cell_name"] == target) & (adata.obs["drug"] == CONTROL)
    for drug in sorted(target_adata.obs["drug"].unique()):
        if drug == CONTROL:
            continue
        condition = target_adata[target_adata.obs["drug"] == drug]
        if condition.n_obs < args.min_drug_cells:
            continue
        key = f"{target}::{drug}"
        if key not in degs:
            continue
        x_true_all = np.log1p(dense_matrix(condition.layers["counts"]))
        x_pred_all = np.log1p(np.asarray(condition.obsm["CPA_pred"]))
        deg_names = [g for g in degs[key] if g in var_pos]
        if len(deg_names) < 2:
            continue
        true_mean_all = x_true_all.mean(0)
        pred_mean_all = x_pred_all.mean(0)
        ctrl_mean_all = x_control.mean(0)
        if cache is not None:
            cache.record(
                f"{target}::{drug}::{mode}",
                split="ood",
                gene_names=list(adata.var_names),
                deg_names_top50=deg_names[:50],
                true_mean_log1p=true_mean_all,
                pred_mean_log1p=pred_mean_all,
                ctrl_mean_log1p=ctrl_mean_all,
                meta={"target_line": target, "drug": drug, "model": mode},
            )

        def _append_row(gene_idx: np.ndarray, n_top: int, deg_mode: str) -> None:
            if len(gene_idx) < 2:
                return
            m = condition_r2_all_and_deg(x_true_all, x_pred_all, x_control, gene_idx)
            x_true = x_true_all[:, gene_idx]
            x_pred = x_pred_all[:, gene_idx]
            true_mean = x_true.mean(0)
            pred_mean = x_pred.mean(0)
            ctrl_mean = x_control[:, gene_idx].mean(0)
            true_lfc = log2_fold_change(true_mean, ctrl_mean, eps=m["log2fc_eps"])
            pred_lfc = log2_fold_change(pred_mean, ctrl_mean, eps=m["log2fc_eps"])
            rows.append(
                dict(
                    target_line=target,
                    drug=drug,
                    model=mode,
                    seed=args.seed,
                    split="ood",  # few-shot: all target drugs are held-out
                    n_top=int(n_top),
                    deg_mode=deg_mode,
                    n_cells=int(condition.n_obs),
                    n_controls=int(controls.n_obs),
                    n_train=int(split_counts.get("train", 0)),
                    n_valid=int(split_counts.get("valid", 0)),
                    n_ood=int(split_counts.get("ood", 0)),
                    n_source_lines=n_source_lines,
                    n_degs=int(len(gene_idx)),
                    r2_mean_all=m["r2_mean_all"],
                    r2_mean_log2fc_all=m["r2_mean_log2fc_all"],
                    r2_var_all=m["r2_var_all"],
                    r2_mean_deg=m["r2_mean_deg"],
                    r2_mean_log2fc_deg=m["r2_mean_log2fc_deg"],
                    r2_var_deg=m["r2_var_deg"],
                    # aliases for figure loaders (log2FC)
                    r2_mean_lfc_all=m["r2_mean_log2fc_all"],
                    r2_mean_lfc_deg=m["r2_mean_log2fc_deg"],
                    r2_mean=m["r2_mean_deg"],
                    r2_var=m["r2_var_deg"],
                    r2_lfc=m["r2_mean_log2fc_deg"],
                    r2_lfc_all=m["r2_mean_log2fc_all"],
                    log2fc_eps=m["log2fc_eps"],
                    r2_delta_log1p_all=m.get("r2_delta_log1p_all"),
                    r2_delta_log1p_deg=m.get("r2_delta_log1p_deg"),
                    pearson_lfc=safe_pearson(true_lfc, pred_lfc),
                    true_lfc_l2=float(np.linalg.norm(true_lfc)),
                    pred_lfc_l2=float(np.linalg.norm(pred_lfc)),
                    true_lfc_mean_abs=float(np.mean(np.abs(true_lfc))),
                    pred_lfc_mean_abs=float(np.mean(np.abs(pred_lfc))),
                    elapsed_train_min=elapsed_min,
                    epochs=args.epochs,
                    batch_size=args.batch_size,
                    trainer_config=args.trainer_config,
                    genotype_mode=args.genotype_mode,
                )
            )

        for n_top in top_ns:
            gene_idx = np.array([var_pos[g] for g in deg_names[:n_top]], dtype=int)
            _append_row(gene_idx, n_top, "rank_topn")

        try:
            pert_mask = (adata.obs["cell_name"] == target) & (adata.obs["drug"] == drug)
            di_thr, thr_mode, n_thr = threshold_deg_idx(adata, ctrl_mask_full.to_numpy(), pert_mask.to_numpy())
            _append_row(di_thr, int(n_thr), f"threshold:{thr_mode}")
        except Exception:
            pass
    return pd.DataFrame(rows)


def completed_pairs(output: pathlib.Path) -> set[tuple]:
    if not output.exists():
        return set()
    df = pd.read_csv(output)
    if df.empty:
        return set()
    genotype = df["genotype_mode"] if "genotype_mode" in df.columns else pd.Series(["binary30"] * len(df))
    epochs = df["epochs"] if "epochs" in df.columns else pd.Series([0] * len(df))
    return set(zip(df["target_line"], df["model"], df.get("seed", pd.Series([0] * len(df))), genotype, epochs))


def append_results(output: pathlib.Path, rows: pd.DataFrame) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        old = pd.read_csv(output)
        combined = pd.concat([old, rows], ignore_index=True)
        subset = ["target_line", "drug", "model", "seed"]
        for col in ("genotype_mode", "epochs", "n_top", "deg_mode"):
            if col in combined.columns:
                subset.append(col)
        combined = combined.drop_duplicates(subset=subset, keep="last")
    else:
        combined = rows
    combined.to_csv(output, index=False)


def print_dry_run_summary(adata, targets: list[str], modes: list[str], args) -> None:
    counts = adata.obs.groupby(["cell_name", "drug"], observed=True).size()
    print("\n=== Tahoe-15 few-shot CV dry run ===")
    print(f"adata: {args.adata}")
    print(f"output: {args.output}")
    print(f"targets ({len(targets)}): {', '.join(targets)}")
    print(f"modes: {', '.join(modes)}")
    print(f"planned trainings: {len(targets) * len(modes)}")
    for target in targets:
        drug_counts = counts.loc[target]
        n_drugs = int(((drug_counts >= args.min_drug_cells) & (drug_counts.index != CONTROL)).sum())
        n_ctrl = int(drug_counts.get(CONTROL, 0))
        n_ood = int(drug_counts[drug_counts.index != CONTROL].sum())
        print(f"  {target}: controls={n_ctrl}, evaluable_drugs={n_drugs}, heldout_drug_cells={n_ood}")


def main() -> None:
    args = parse_args()
    if args.smoke:
        args.epochs = min(args.epochs, 3)
        args.batch_size = min(args.batch_size, 256)
        args.early_stopping_patience = min(args.early_stopping_patience, 5)
        args.check_val_every_n_epoch = 1
        if args.max_targets is None and args.targets == "all":
            args.max_targets = 1

    modes = split_csv(args.modes)
    invalid_modes = sorted(set(modes) - {"free", "mutation"})
    if invalid_modes:
        raise ValueError(f"Unknown modes: {invalid_modes}")

    np.random.seed(args.seed)
    torch.manual_seed(args.seed)
    t0 = time.time()

    adata, mut_names, mut_by_line, eligible_lines = prepare_adata(
        args.adata,
        args.min_control_cells,
        parse_doses=args.parse_doses,
    )
    if args.genotype_mode != "binary30" or not mut_by_line:
        rich_mat, mut_names = genotype_matrix_for_lines(eligible_lines, mode=args.genotype_mode)
        mut_by_line = {line: rich_mat.loc[line].to_numpy(dtype=np.float32) for line in rich_mat.index}
        print(
            f"genotype mode {args.genotype_mode}: {len(mut_names)} features across {len(mut_by_line)} lines",
            flush=True,
        )
    targets = select_targets(
        adata,
        eligible_lines,
        args.targets,
        args.max_targets,
        args.min_drug_cells,
    )

    if args.dry_run:
        print_dry_run_summary(adata, targets, modes, args)
        return

    done = set() if args.overwrite else completed_pairs(args.output)
    degs = compute_degs(adata, targets, args.min_deg_cells, args.deg_n_genes)
    smiles_to_vec = load_or_build_molformer_embeddings(adata, args.embedding_cache)

    for target in targets:
        for mode in modes:
            pair = (target, mode, args.seed, args.genotype_mode, args.epochs)
            if pair in done and not args.overwrite:
                print(f"[skip] {target} | {mode} | {args.genotype_mode} | ep={args.epochs}: already present", flush=True)
                continue
            rows = train_predict_score(
                adata,
                target,
                mode,
                degs,
                smiles_to_vec,
                mut_by_line,
                mut_names,
                args,
            )
            if rows.empty:
                print(f"[warn] {target} | {mode}: no scoreable conditions", flush=True)
                continue
            append_results(args.output, rows)
            print(f"[write] {args.output} +{len(rows)} rows", flush=True)

    print(f"=== DONE {(time.time() - t0) / 60:.1f} min ===", flush=True)


if __name__ == "__main__":
    main()
