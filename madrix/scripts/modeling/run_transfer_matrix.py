"""Train per-line MADRIX/CPA models and evaluate cross-line drug transfer.

The command is import-safe, never saves trained models, and writes its raw
metric table beneath ``output/modeling`` by default.
"""

from __future__ import annotations

import argparse
import os
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from madrix.scripts.common.paths import CACHE, DATASETS, MODELING_OUTPUT

CONTROL = "DMSO_TF"


def _truthy(value: str | None) -> bool:
    return bool(value and value.lower() not in {"0", "false", "no", "off"})


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATASETS / "tahoe_lung_full.h5ad")
    parser.add_argument("--output", type=Path, default=MODELING_OUTPUT / "transfer_matrix.csv")
    parser.add_argument("--embedding-cache", type=Path, default=CACHE / "molformer_tahoe15_cache.npz")
    parser.add_argument("--lines", default=os.environ.get("TRANSFER_LINES", ""), help="Comma-separated cell lines")
    parser.add_argument("--epochs", type=int, default=60)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--min-cells", type=int, default=5)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--smoke", action="store_true", default=_truthy(os.environ.get("SMOKE")))
    return parser


def _reset_cpa(cpa_module) -> None:
    for attribute in ("pert_encoder", "pert_smiles_map", "covars_encoder"):
        if hasattr(cpa_module.CPA, attribute):
            setattr(cpa_module.CPA, attribute, None)


def _prepare_data(path: Path):
    import scanpy as sc

    adata = sc.read_h5ad(path)
    adata.X = adata.layers["counts"].copy()
    adata.obs["control"] = (adata.obs["drug"] == CONTROL).astype(int)
    adata.obs["dose_value"] = 1.0
    adata.obs["log_dose"] = 0.0
    adata.obs["canonical_smiles"] = adata.obs["canonical_smiles"].astype(str)
    adata.obs.loc[adata.obs["drug"] == CONTROL, "canonical_smiles"] = "CS(=O)C"
    first = adata.obs.groupby("drug", observed=True)["canonical_smiles"].first()
    bad = first[(first == "") | first.isna() | (first == "nan")].index
    if len(bad):
        adata = adata[~adata.obs["drug"].isin(bad)].copy()
    adata.obs["drug"] = adata.obs["drug"].astype(str).str.replace("+", "plus", regex=False)
    return adata


def _compute_degs(adata, lines: list[str]) -> dict[str, list[str]]:
    import scanpy as sc

    degs: dict[str, list[str]] = {}
    for line in lines:
        normalized = adata[adata.obs["cell_name"] == line].copy()
        sc.pp.normalize_total(normalized, target_sum=1e4)
        sc.pp.log1p(normalized)
        normalized.obs["drug"] = normalized.obs["drug"].astype("category")
        counts = normalized.obs["drug"].value_counts()
        eligible = counts[(counts >= 3) & (counts.index != CONTROL)].index.tolist()
        normalized = normalized[normalized.obs["drug"].isin([CONTROL, *eligible])].copy()
        normalized.obs["drug"] = normalized.obs["drug"].cat.remove_unused_categories()
        sc.tl.rank_genes_groups(normalized, groupby="drug", reference=CONTROL, n_genes=50, method="t-test")
        names = normalized.uns["rank_genes_groups"]["names"]
        for drug in names.dtype.names:
            degs[f"{line}_{drug}"] = list(names[drug])
    return degs


def _load_embeddings(smiles: list[str], path: Path) -> dict[str, np.ndarray]:
    import torch

    if path.exists():
        cached = np.load(path, allow_pickle=False)
        lookup = dict(zip((str(value) for value in cached["smiles"]), cached["embeddings"].astype(np.float32)))
        missing = [value for value in smiles if value not in lookup]
        if missing:
            raise RuntimeError(f"MoLFormer cache is missing {len(missing)} SMILES")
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
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, smiles=np.asarray(smiles), embeddings=np.stack([vectors[x] for x in smiles]))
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


def _setup(cpa_module, adata) -> None:
    cpa_module.CPA.setup_anndata(adata, perturbation_key="drug", dosage_key="log_dose",
        control_group=CONTROL, smiles_key="canonical_smiles", is_count_data=True,
        categorical_covariate_keys=[], deg_uns_key=None, max_comb_len=1)


def _score(adata, line: str, vocabulary: set[str], degs: dict[str, list[str]], min_cells: int):
    from sklearn.metrics import r2_score

    control = adata[adata.obs["drug"] == CONTROL]
    control_values = np.log1p(np.asarray(control.layers["counts"].todense()))
    mean_deg, log_fold_change, mean_all = [], [], []
    for drug in vocabulary & set(adata.obs["drug"].unique()):
        cells = adata[adata.obs["drug"] == drug]
        key = f"{line}_{drug}"
        if cells.n_obs < min_cells or key not in degs:
            continue
        truth = np.log1p(np.asarray(cells.layers["counts"].todense()))
        prediction = np.log1p(np.asarray(cells.obsm["CPA_pred"]))
        mean_all.append(r2_score(truth.mean(0), prediction.mean(0)))
        indices = np.where(np.isin(adata.var_names, degs[key][:20]))[0]
        truth_deg, prediction_deg = truth[:, indices], prediction[:, indices]
        baseline = control_values[:, indices].mean(0)
        mean_deg.append(r2_score(truth_deg.mean(0), prediction_deg.mean(0)))
        log_fold_change.append(r2_score(truth_deg.mean(0) - baseline, prediction_deg.mean(0) - baseline))
    return mean_deg, log_fold_change, mean_all


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    os.environ.setdefault("TOKENIZERS_PARALLELISM", "false")
    os.environ.setdefault("HF_HUB_OFFLINE", "1")
    warnings.filterwarnings("ignore")

    import cpa
    from madrix.scripts.modeling.configs.sciplex3_chemcpa import ae_hparams, trainer_params

    started = time.time()
    epochs = min(args.epochs, 2) if args.smoke else args.epochs
    adata = _prepare_data(args.data)
    control_counts = adata.obs[adata.obs["drug"] == CONTROL].groupby("cell_name", observed=True).size()
    lines = sorted(line for line in adata.obs["cell_name"].unique() if control_counts.get(line, 0) >= args.min_cells)
    selected = {item.strip() for item in args.lines.split(",") if item.strip()}
    if selected:
        lines = [line for line in lines if line in selected]
    if args.smoke:
        lines = lines[:2]
    if not lines:
        raise ValueError("No eligible cell lines were selected")

    degs = _compute_degs(adata, lines)
    vectors = _load_embeddings(sorted(adata.obs["canonical_smiles"].unique()), args.embedding_cache)
    rows: list[dict] = []
    for index, source_line in enumerate(lines, start=1):
        source = adata[adata.obs["cell_name"] == source_line].copy()
        source.X = source.layers["counts"].copy()
        rng = np.random.default_rng(args.seed)
        split = np.full(source.n_obs, "train", dtype=object)
        non_control = np.where((source.obs["drug"] != CONTROL).to_numpy())[0]
        split[rng.choice(non_control, max(1, int(0.1 * len(non_control))), replace=False)] = "valid"
        source.obs["split"] = split

        _reset_cpa(cpa)
        _setup(cpa, source)
        base = cpa.CPA(adata=source, split_key="split", train_split="train", valid_split="valid", **ae_hparams)
        model = cpa.CPA(adata=source, split_key="split", train_split="train", valid_split="valid",
            drug_embeddings=_drug_embedding(base, vectors), **ae_hparams)
        model.train(plan_kwargs=trainer_params, max_epochs=epochs, use_gpu=False, batch_size=args.batch_size,
            early_stopping_patience=8, check_val_every_n_epoch=5, save_path=False)
        vocabulary = {drug for drug in model.pert_encoder if drug != "<PAD>"}

        for target_line in lines:
            target = adata[(adata.obs["cell_name"] == target_line) & (adata.obs["drug"].isin(vocabulary | {CONTROL}))].copy()
            target.X = target.layers["counts"].copy()
            target.obs["split"] = "train"
            _setup(cpa, target)
            model.predict(target, batch_size=1024)
            mean_deg, log_fold_change, mean_all = _score(target, target_line, vocabulary, degs, args.min_cells)
            rows.append({"src": source_line, "tgt": target_line, "n_drugs": len(mean_deg),
                "r2_mean": float(np.median(mean_deg)) if mean_deg else np.nan,
                "r2_mean_all": float(np.median(mean_all)) if mean_all else np.nan,
                "r2_lfc": float(np.median(log_fold_change)) if log_fold_change else np.nan})
        print(f"[{index}/{len(lines)}] source={source_line}", flush=True)

    frame = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output, index=False)
    diagonal = frame[frame.src == frame.tgt]["r2_mean"].median()
    off_diagonal = frame[frame.src != frame.tgt]["r2_mean"].median()
    print(f"Wrote {args.output}; diagonal={diagonal:.3f}, off-diagonal={off_diagonal:.3f}", flush=True)
    print(f"Completed in {(time.time() - started) / 60:.1f} minutes", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
