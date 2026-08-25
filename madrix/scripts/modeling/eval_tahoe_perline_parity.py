#!/usr/bin/env python3
"""Re-evaluate Tahoe per-line checkpoints with sci-Plex-parity metrics.

Writes ignored full and OOD metric tables beneath ``output/modeling/perline``.

Hard-line checkpoints (dose-restored retrain) use real log_dose; older lines use
the historical constant dose (log_dose=0) they were trained with.
"""

from __future__ import annotations

import argparse
import os
import pathlib
import sys
import time
import warnings

import numpy as np
import pandas as pd
import scanpy as sc

os.environ["TOKENIZERS_PARALLELISM"] = "false"
os.environ.setdefault("HF_HUB_OFFLINE", "1")
warnings.filterwarnings("ignore")

from madrix.scripts.common.paths import DATASETS, LIGHTNING_LOGS, MODELING_OUTPUT, REPO_ROOT

ROOT = REPO_ROOT

import cpa
from madrix.scripts.common.deg_threshold import threshold_deg_idx
from madrix.scripts.common.eval_r2 import condition_r2_all_and_deg, resolved_log2fc_eps
from madrix.scripts.common.log2fc_means_cache import Log2fcMeansCache

DATA = DATASETS
RES = MODELING_OUTPUT / "perline"
LOGS = LIGHTNING_LOGS
CONTROL = "DMSO_TF"
MIN_CELLS = 5
TOPN = [10, 20, 50]
SEED = 0
# Retrained with real dose in run_perline_hardlines.py
REAL_DOSE_LINES = {"NCI-H596", "NCI-H2122", "NCI-H661", "SW 1271"}


def _line_ckpt_name(line: str) -> str:
    return f"perline_{line.replace(' ', '_')}"


def reset_cpa() -> None:
    for a in ["pert_encoder", "pert_smiles_map", "covars_encoder"]:
        if hasattr(cpa.CPA, a):
            setattr(cpa.CPA, a, None)


def compute_degs(adata) -> dict[str, list[str]]:
    deg: dict[str, list[str]] = {}
    for cl in adata.obs["cell_name"].unique():
        sub = adata[adata.obs["cell_name"] == cl]
        if (sub.obs["drug"] == CONTROL).sum() < MIN_CELLS:
            continue
        nb = sub.copy()
        sc.pp.normalize_total(nb, target_sum=1e4)
        sc.pp.log1p(nb)
        nb.obs["drug"] = nb.obs["drug"].astype("category")
        cnt = nb.obs["drug"].value_counts()
        el = cnt[(cnt >= 3) & (cnt.index != CONTROL)].index.tolist()
        if not el:
            continue
        nb = nb[nb.obs["drug"].isin([CONTROL] + el)].copy()
        nb.obs["drug"] = nb.obs["drug"].cat.remove_unused_categories()
        sc.tl.rank_genes_groups(nb, groupby="drug", reference=CONTROL, n_genes=50, method="t-test")
        nmn = nb.uns["rank_genes_groups"]["names"]
        for d in nmn.dtype.names:
            deg[f"{cl}_{d}"] = list(nmn[d])
    return deg


def assign_split(sub, ood_drugs: set[str]) -> np.ndarray:
    split = np.array(["train"] * sub.n_obs, dtype=object)
    split[sub.obs["drug"].isin(ood_drugs).values] = "ood"
    pool = np.where((split == "train") & (sub.obs["drug"].values != CONTROL))[0]
    if len(pool):
        vi = np.random.default_rng(SEED).choice(pool, size=max(1, int(0.1 * len(pool))), replace=False)
        split[vi] = "valid"
    return split


def prepare_dose(sub, line: str) -> None:
    if line in REAL_DOSE_LINES:
        if "dose_value" not in sub.obs.columns:
            sub.obs["dose_value"] = 1.0
        if "log_dose" not in sub.obs.columns:
            dv = pd.to_numeric(sub.obs["dose_value"], errors="coerce").fillna(1.0)
            sub.obs["log_dose"] = np.log1p(dv.clip(lower=0))
        else:
            sub.obs["log_dose"] = pd.to_numeric(sub.obs["log_dose"], errors="coerce").fillna(0.0)
    else:
        # Match historical training (dose zeroed)
        sub.obs["dose_value"] = 1.0
        sub.obs["log_dose"] = 0.0


def main() -> None:
    argparse.ArgumentParser(description=__doc__).parse_args()
    RES.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    prior_path = RES / "perline_ood_drug.csv"
    prior = pd.read_csv(prior_path) if prior_path.exists() else None
    prior_ood = (
        prior.groupby("line")["drug"].apply(lambda s: set(s.astype(str))).to_dict() if prior is not None else {}
    )

    adata = sc.read_h5ad(DATA / "tahoe_lung_full.h5ad")
    adata.X = adata.layers["counts"].copy()
    adata.obs["control"] = (adata.obs["drug"] == CONTROL).astype(int)
    adata.obs["canonical_smiles"] = adata.obs["canonical_smiles"].astype(str)
    adata.obs.loc[adata.obs["drug"] == CONTROL, "canonical_smiles"] = "CS(=O)C"
    bad = (
        adata.obs.groupby("drug")["canonical_smiles"]
        .first()
        .pipe(lambda s: s[(s == "") | s.isna() | (s == "nan")])
        .index.tolist()
    )
    if bad:
        adata = adata[~adata.obs["drug"].isin(bad)].copy()
    adata.obs["drug"] = adata.obs["drug"].astype(str).str.replace("+", "plus", regex=False)
    print(f"data {adata.shape}", flush=True)

    deg = compute_degs(adata)
    print(f"DEG entries {len(deg)}", flush=True)

    lines = sorted(set(adata.obs["cell_name"].unique()) & set(prior_ood.keys())) if prior_ood else sorted(
        adata.obs["cell_name"].unique()
    )
    rows: list[dict] = []
    skipped: list[tuple[str, str]] = []
    cache = Log2fcMeansCache("perline", expected_total=800)

    for li, line in enumerate(lines):
        ckpt = LOGS / _line_ckpt_name(line)
        if not ckpt.exists():
            skipped.append((line, "no checkpoint"))
            print(f"SKIP {line}: no checkpoint", flush=True)
            continue
        sub = adata[adata.obs["cell_name"] == line].copy()
        sub.X = sub.layers["counts"].copy()
        prepare_dose(sub, line)
        ood_drugs = prior_ood.get(line, set())
        if not ood_drugs:
            # Reconstruct OOD as 20% of usable drugs (same seed as training)
            cnt = sub.obs["drug"].value_counts()
            usable = [d for d in cnt.index if d != CONTROL and cnt[d] >= MIN_CELLS and f"{line}_{d}" in deg]
            n_ood = max(3, int(0.2 * len(usable))) if usable else 0
            ood_drugs = set(np.random.default_rng(SEED).choice(usable, size=n_ood, replace=False)) if n_ood else set()
        sub.obs["split"] = assign_split(sub, ood_drugs)

        try:
            reset_cpa()
            cpa.CPA.setup_anndata(
                sub,
                perturbation_key="drug",
                dosage_key="log_dose",
                control_group=CONTROL,
                smiles_key="canonical_smiles",
                is_count_data=True,
                categorical_covariate_keys=[],
                deg_uns_key=None,
                max_comb_len=1,
            )
            model = cpa.CPA.load(str(ckpt), adata=sub, use_gpu=False)
            model.predict(sub, batch_size=1024)
        except Exception as e:
            skipped.append((line, f"{type(e).__name__}: {str(e)[:120]}"))
            print(f"ERR {line}: {e}", flush=True)
            continue

        ctrl_mask = (sub.obs["drug"] == CONTROL).to_numpy()
        xc = np.log1p(np.asarray(sub[ctrl_mask].layers["counts"].todense()))
        conds = (
            sub.obs.loc[sub.obs["drug"] != CONTROL, ["drug", "split"]]
            .drop_duplicates()
            .sort_values(["split", "drug"])
        )
        ndr = 0
        for _, r in conds.iterrows():
            drug, split = str(r["drug"]), str(r["split"])
            key = f"{line}_{drug}"
            if key not in deg:
                continue
            drug_mask = (sub.obs["drug"] == drug).to_numpy()
            if int(drug_mask.sum()) < MIN_CELLS:
                continue
            cc = sub[drug_mask]
            xt = np.log1p(np.asarray(cc.layers["counts"].todense()))
            xp = np.log1p(np.asarray(cc.obsm["CPA_pred"]))
            dose = float(pd.to_numeric(cc.obs["log_dose"], errors="coerce").median())
            cache.record(
                f"{line}::{drug}::{split}",
                split=str(split),
                gene_names=list(sub.var_names),
                deg_names_top50=list(deg[key][:50]),
                true_mean_log1p=xt.mean(0),
                pred_mean_log1p=xp.mean(0),
                ctrl_mean_log1p=xc.mean(0),
                meta={"line": line, "drug": drug},
            )
            for n in TOPN:
                di = np.where(np.isin(sub.var_names, deg[key][:n]))[0]
                if len(di) < 2:
                    continue
                m = condition_r2_all_and_deg(xt, xp, xc, di)
                rows.append(
                    dict(
                        line=line,
                        drug=drug,
                        dose=dose,
                        split=split,
                        n_top=n,
                        n_cells=int(cc.n_obs),
                        deg_mode="rank_topn",
                        n_degs=int(len(di)),
                        r2_mean_all=m["r2_mean_all"],
                        r2_mean_log2fc_all=m["r2_mean_log2fc_all"],
                        r2_var_all=m["r2_var_all"],
                        r2_mean_deg=m["r2_mean_deg"],
                        r2_mean_log2fc_deg=m["r2_mean_log2fc_deg"],
                        r2_var_deg=m["r2_var_deg"],
                        # aliases: lfc columns now store log2FC (Methods)
                        r2_mean_lfc_all=m["r2_mean_log2fc_all"],
                        r2_mean_lfc_deg=m["r2_mean_log2fc_deg"],
                        log2fc_eps=m["log2fc_eps"],
                        r2_delta_log1p_all=m.get("r2_delta_log1p_all"),
                        r2_delta_log1p_deg=m.get("r2_delta_log1p_deg"),
                    )
                )
                ndr += 1
            try:
                di_thr, thr_mode, n_thr = threshold_deg_idx(sub, ctrl_mask, drug_mask)
            except Exception:
                di_thr, thr_mode, n_thr = np.array([], dtype=int), "error", 0
            if len(di_thr) >= 2:
                m = condition_r2_all_and_deg(xt, xp, xc, di_thr)
                rows.append(
                    dict(
                        line=line,
                        drug=drug,
                        dose=dose,
                        split=split,
                        n_top=int(n_thr),
                        n_cells=int(cc.n_obs),
                        deg_mode=f"threshold:{thr_mode}",
                        n_degs=int(n_thr),
                        r2_mean_all=m["r2_mean_all"],
                        r2_mean_log2fc_all=m["r2_mean_log2fc_all"],
                        r2_var_all=m["r2_var_all"],
                        r2_mean_deg=m["r2_mean_deg"],
                        r2_mean_log2fc_deg=m["r2_mean_log2fc_deg"],
                        r2_var_deg=m["r2_var_deg"],
                        r2_mean_lfc_all=m["r2_mean_log2fc_all"],
                        r2_mean_lfc_deg=m["r2_mean_log2fc_deg"],
                        log2fc_eps=m["log2fc_eps"],
                        r2_delta_log1p_all=m.get("r2_delta_log1p_all"),
                        r2_delta_log1p_deg=m.get("r2_delta_log1p_deg"),
                    )
                )
                ndr += 1
        print(
            f"[{li + 1}/{len(lines)}] {line}: dose={'real' if line in REAL_DOSE_LINES else 'const'} "
            f"rows={ndr} ({(time.time() - t0) / 60:.1f} min)",
            flush=True,
        )

    R = pd.DataFrame(rows)
    if len(R):
        cols = [
            "line",
            "drug",
            "dose",
            "split",
            "n_top",
            "n_cells",
            "deg_mode",
            "n_degs",
            "r2_mean_all",
            "r2_mean_log2fc_all",
            "r2_var_all",
            "r2_mean_deg",
            "r2_mean_log2fc_deg",
            "r2_var_deg",
            "r2_mean_lfc_all",
            "r2_mean_lfc_deg",
            "log2fc_eps",
            "r2_delta_log1p_all",
            "r2_delta_log1p_deg",
        ]
        R = R[[c for c in cols if c in R.columns]]
        full_path = RES / "perline_metrics.csv"
        R.to_csv(full_path, index=False)
        deg_path, all_path = cache.write()
        if deg_path:
            print(f"cached DEG means -> {deg_path}", flush=True)
        if all_path:
            print(f"cached all-gene subsample -> {all_path}", flush=True)
        print(f"log2fc_eps={resolved_log2fc_eps()}", flush=True)

        # Figure-compatible OOD n_top=20 (r2_lfc = log2FC)
        ood20 = R[(R["split"] == "ood") & (R["n_top"] == 20)].copy()
        if "deg_mode" in ood20.columns:
            ood20 = ood20[ood20["deg_mode"] == "rank_topn"].copy()
        ood_legacy = pd.DataFrame(
            {
                "line": ood20["line"],
                "drug": ood20["drug"],
                "n_cells": ood20["n_cells"],
                "r2_mean_all": ood20["r2_mean_all"],
                "r2_lfc_all": ood20["r2_mean_log2fc_all"],
                "r2_mean": ood20["r2_mean_deg"],
                "r2_lfc": ood20["r2_mean_log2fc_deg"],
                "r2_mean_log2fc_all": ood20["r2_mean_log2fc_all"],
                "r2_mean_log2fc_deg": ood20["r2_mean_log2fc_deg"],
            }
        )
        ood_legacy.to_csv(RES / "perline_ood_drug.csv", index=False)

        print(f"\nwrote {full_path} ({len(R)} rows)", flush=True)
        print(f"wrote {RES / 'perline_ood_drug.csv'} ({len(ood_legacy)} OOD n_top=20 rows)", flush=True)
        print("\n=== OOD n_top=20 medians by line (mean → log2FC) ===", flush=True)
        print(
            ood20.groupby("line")[["r2_mean_all", "r2_mean_log2fc_all", "r2_mean_deg", "r2_mean_log2fc_deg"]]
            .median()
            .sort_values("r2_mean_log2fc_deg")
            .round(3)
            .to_string(),
            flush=True,
        )
        print("\n=== overall split medians n_top=20 ===", flush=True)
        print(
            R[R["n_top"] == 20]
            .groupby("split")[["r2_mean_all", "r2_mean_log2fc_all", "r2_mean_deg", "r2_mean_log2fc_deg"]]
            .median()
            .round(3)
            .to_string(),
            flush=True,
        )
    print("skipped:", skipped, flush=True)
    print(f"=== DONE {(time.time() - t0) / 60:.1f} min ===", flush=True)


if __name__ == "__main__":
    main()
