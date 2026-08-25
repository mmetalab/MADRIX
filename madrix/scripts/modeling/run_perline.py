"""Train one MADRIX/CPA model per Tahoe lung line and score held-out drugs.

The command is import-safe. By default it writes metrics to ``output/modeling``
and explicit CPA checkpoints to ``lightning_logs``. ``SMOKE=1`` and
``PERLINE_ONLY=A549,H358`` remain supported environment aliases.
"""

from __future__ import annotations

import argparse
import os
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from madrix.scripts.common.paths import CACHE, DATASETS, LIGHTNING_LOGS, MODELING_OUTPUT

CONTROL = "DMSO_TF"
MIN_CELLS_FALLBACKS = (15, 10, 5)


def _truthy(value: str | None) -> bool:
    return bool(value and value.lower() not in {"0", "false", "no", "off"})


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATASETS / "tahoe_lung_full.h5ad")
    parser.add_argument("--output-dir", type=Path, default=MODELING_OUTPUT / "perline")
    parser.add_argument("--embedding-cache", type=Path, default=CACHE / "molformer_tahoe15_cache.npz")
    parser.add_argument("--checkpoint-dir", type=Path, default=LIGHTNING_LOGS)
    parser.add_argument("--lines", default=os.environ.get("PERLINE_ONLY", ""), help="Comma-separated cell lines")
    parser.add_argument("--epochs", type=int, default=100)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--ood-fraction", type=float, default=0.2)
    parser.add_argument("--min-usable-drugs", type=int, default=12)
    parser.add_argument("--smoke", action="store_true", default=_truthy(os.environ.get("SMOKE")))
    return parser


def _reset_cpa(cpa_module) -> None:
    for attribute in ("pert_encoder", "pert_smiles_map", "covars_encoder"):
        if hasattr(cpa_module.CPA, attribute):
            setattr(cpa_module.CPA, attribute, None)


def _load_embeddings(smiles: list[str], cache_path: Path) -> dict[str, np.ndarray]:
    import torch

    if cache_path.exists():
        cached = np.load(cache_path, allow_pickle=False)
        lookup = dict(zip((str(value) for value in cached["smiles"]), cached["embeddings"].astype(np.float32)))
        missing = [value for value in smiles if value not in lookup]
        if missing:
            raise RuntimeError(f"MoLFormer cache is missing {len(missing)} SMILES, including {missing[:3]}")
        return {value: lookup[value] for value in smiles}

    from transformers import AutoModel, AutoTokenizer

    tokenizer = AutoTokenizer.from_pretrained("DeepChem/MoLFormer-c3-1.1B", trust_remote_code=True)
    model = AutoModel.from_pretrained(
        "DeepChem/MoLFormer-c3-1.1B", deterministic_eval=True, trust_remote_code=True
    ).eval()
    vectors: dict[str, np.ndarray] = {}
    with torch.no_grad():
        for start in range(0, len(smiles), 64):
            batch = smiles[start : start + 64]
            encoded = tokenizer(batch, padding=True, truncation=True, max_length=128, return_tensors="pt")
            for value, vector in zip(batch, model(**encoded).pooler_output.numpy()):
                vectors[value] = vector.astype(np.float32)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache_path, smiles=np.asarray(smiles), embeddings=np.stack([vectors[x] for x in smiles]))
    return vectors


def _drug_embedding(model, vectors: dict[str, np.ndarray]):
    import torch
    from torch import nn

    drugs = [drug for drug in model.pert_encoder if drug != "<PAD>"]
    matrix = np.stack([vectors[model.pert_smiles_map[drug]] for drug in drugs])
    embedding = nn.Embedding(len(model.pert_encoder), matrix.shape[1], padding_idx=0)
    weights = np.concatenate([np.zeros((1, matrix.shape[1]), np.float32), matrix], axis=0)
    embedding.weight.data.copy_(torch.tensor(weights))
    embedding.weight.requires_grad = False
    return embedding


def _prepare_data(path: Path):
    import scanpy as sc

    adata = sc.read_h5ad(path)
    adata.X = adata.layers["counts"].copy()
    adata.obs["control"] = (adata.obs["drug"] == CONTROL).astype(int)
    if "dose_value" not in adata.obs:
        adata.obs["dose_value"] = 1.0
    if "log_dose" not in adata.obs:
        dose = pd.to_numeric(adata.obs["dose_value"], errors="coerce").fillna(1.0)
        adata.obs["log_dose"] = np.log1p(dose.clip(lower=0))
    else:
        adata.obs["log_dose"] = pd.to_numeric(adata.obs["log_dose"], errors="coerce").fillna(0.0)
    adata.obs["canonical_smiles"] = adata.obs["canonical_smiles"].astype(str)
    adata.obs.loc[adata.obs["drug"] == CONTROL, "canonical_smiles"] = "CS(=O)C"
    first = adata.obs.groupby("drug", observed=True)["canonical_smiles"].first()
    bad = first[(first == "") | first.isna() | (first == "nan")].index
    if len(bad):
        adata = adata[~adata.obs["drug"].isin(bad)].copy()
    adata.obs["drug"] = adata.obs["drug"].astype(str).str.replace("+", "plus", regex=False)
    return adata


def _compute_degs(adata, min_cells: int = 15) -> dict[str, list[str]]:
    import scanpy as sc

    degs: dict[str, list[str]] = {}
    for line in adata.obs["cell_name"].unique():
        subset = adata[adata.obs["cell_name"] == line]
        if (subset.obs["drug"] == CONTROL).sum() < min_cells:
            continue
        normalized = subset.copy()
        sc.pp.normalize_total(normalized, target_sum=1e4)
        sc.pp.log1p(normalized)
        normalized.obs["drug"] = normalized.obs["drug"].astype("category")
        counts = normalized.obs["drug"].value_counts()
        eligible = counts[(counts >= 3) & (counts.index != CONTROL)].index.tolist()
        if not eligible:
            continue
        normalized = normalized[normalized.obs["drug"].isin([CONTROL, *eligible])].copy()
        normalized.obs["drug"] = normalized.obs["drug"].cat.remove_unused_categories()
        sc.tl.rank_genes_groups(normalized, groupby="drug", reference=CONTROL, n_genes=50, method="t-test")
        names = normalized.uns["rank_genes_groups"]["names"]
        for drug in names.dtype.names:
            degs[f"{line}_{drug}"] = list(names[drug])
    return degs


def _write_metrics(rows: list[dict], output_dir: Path, smoke: bool, selected_lines: bool) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    metrics_path = output_dir / ("perline_metrics_smoke.csv" if smoke else "perline_metrics.csv")
    ood_path = output_dir / ("perline_ood_drug_smoke.csv" if smoke else "perline_ood_drug.csv")
    frame = pd.DataFrame(rows)
    if frame.empty:
        print("No evaluable conditions were produced.", flush=True)
        return
    if selected_lines and metrics_path.exists() and not smoke:
        previous = pd.read_csv(metrics_path)
        previous = previous[~previous["line"].isin(frame["line"].unique())]
        frame = pd.concat([previous, frame], ignore_index=True)
    frame.to_csv(metrics_path, index=False)
    ood20 = frame[(frame["split"] == "ood") & (frame["n_top"] == 20)].copy()
    pd.DataFrame({
        "line": ood20["line"], "drug": ood20["drug"], "n_cells": ood20["n_cells"],
        "r2_mean_all": ood20["r2_mean_all"], "r2_lfc_all": ood20["r2_mean_log2fc_all"],
        "r2_mean": ood20["r2_mean_deg"], "r2_lfc": ood20["r2_mean_log2fc_deg"],
    }).to_csv(ood_path, index=False)
    print(f"Wrote {metrics_path} and {ood_path}", flush=True)


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")
    os.environ.setdefault("HF_HUB_OFFLINE", "1")
    warnings.filterwarnings("ignore")

    import cpa
    from madrix.scripts.common.eval_r2 import condition_r2_all_and_deg
    from madrix.scripts.modeling.configs.sciplex3_chemcpa import ae_hparams, trainer_params

    started = time.time()
    epochs = min(args.epochs, 2) if args.smoke else args.epochs
    adata = _prepare_data(args.data)
    degs = _compute_degs(adata)
    vectors = _load_embeddings(sorted(adata.obs["canonical_smiles"].unique()), args.embedding_cache)
    lines = adata.obs["cell_name"].value_counts().index.tolist()
    selected = {item.strip() for item in args.lines.split(",") if item.strip()}
    if selected:
        lines = [line for line in lines if line in selected]
    if args.smoke:
        lines = lines[:1]

    rows: list[dict] = []
    skipped: list[tuple[str, str]] = []
    for index, line in enumerate(lines, start=1):
        subset = adata[adata.obs["cell_name"] == line].copy()
        subset.X = subset.layers["counts"].copy()
        counts = subset.obs["drug"].value_counts()
        control_count = int((subset.obs["drug"] == CONTROL).sum())
        usable: list[str] = []
        floor = None
        for candidate_floor in MIN_CELLS_FALLBACKS:
            candidate = [drug for drug in counts.index if drug != CONTROL and counts[drug] >= candidate_floor and f"{line}_{drug}" in degs]
            if control_count >= candidate_floor and len(candidate) >= args.min_usable_drugs:
                floor, usable = candidate_floor, candidate
                break
        if floor is None:
            skipped.append((line, "insufficient control cells or eligible drugs"))
            continue

        rng = np.random.default_rng(args.seed)
        n_ood = max(3, int(args.ood_fraction * len(usable)))
        ood_drugs = set(rng.choice(usable, size=n_ood, replace=False))
        split = np.full(subset.n_obs, "train", dtype=object)
        is_ood = subset.obs["drug"].isin(ood_drugs).to_numpy()
        split[is_ood] = "ood"
        pool = np.where((~is_ood) & (subset.obs["drug"] != CONTROL).to_numpy())[0]
        split[rng.choice(pool, size=max(1, int(0.1 * len(pool))), replace=False)] = "valid"
        subset.obs["split"] = split

        _reset_cpa(cpa)
        cpa.CPA.setup_anndata(subset, perturbation_key="drug", dosage_key="log_dose", control_group=CONTROL,
            smiles_key="canonical_smiles", is_count_data=True, categorical_covariate_keys=[], deg_uns_key=None, max_comb_len=1)
        base = cpa.CPA(adata=subset, split_key="split", train_split="train", valid_split="valid", test_split="ood", **ae_hparams)
        model = cpa.CPA(adata=subset, split_key="split", train_split="train", valid_split="valid", test_split="ood",
            drug_embeddings=_drug_embedding(base, vectors), **ae_hparams)
        checkpoint = args.checkpoint_dir / f"perline_{line.replace(' ', '_')}"
        model.train(plan_kwargs=trainer_params, max_epochs=epochs, use_gpu=False, batch_size=args.batch_size,
            early_stopping_patience=10, check_val_every_n_epoch=5, save_path=str(checkpoint))
        model.predict(subset, batch_size=1024)

        control = subset[subset.obs["drug"] == CONTROL]
        x_control = np.log1p(np.asarray(control.layers["counts"].todense()))
        conditions = subset.obs.loc[subset.obs["drug"] != CONTROL, ["drug", "split"]].drop_duplicates()
        for condition in conditions.itertuples(index=False):
            drug, split_name = str(condition.drug), str(condition.split)
            cells = subset[subset.obs["drug"] == drug]
            key = f"{line}_{drug}"
            if cells.n_obs < floor or key not in degs:
                continue
            truth = np.log1p(np.asarray(cells.layers["counts"].todense()))
            prediction = np.log1p(np.asarray(cells.obsm["CPA_pred"]))
            for n_top in (10, 20, 50):
                indices = np.where(np.isin(subset.var_names, degs[key][:n_top]))[0]
                if len(indices) < 2:
                    continue
                metric = condition_r2_all_and_deg(truth, prediction, x_control, indices)
                rows.append({"line": line, "drug": drug, "split": split_name, "n_top": n_top,
                    "n_cells": int(cells.n_obs), "min_cells": floor,
                    "r2_mean_all": metric["r2_mean_all"], "r2_mean_log2fc_all": metric["r2_mean_log2fc_all"],
                    "r2_var_all": metric["r2_var_all"], "r2_mean_deg": metric["r2_mean_deg"],
                    "r2_mean_log2fc_deg": metric["r2_mean_log2fc_deg"], "r2_var_deg": metric["r2_var_deg"]})
        print(f"[{index}/{len(lines)}] {line}: {len(usable)} eligible drugs", flush=True)

    _write_metrics(rows, args.output_dir, args.smoke, bool(selected))
    print(f"Skipped: {skipped}", flush=True)
    print(f"Completed in {(time.time() - started) / 60:.1f} minutes", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
