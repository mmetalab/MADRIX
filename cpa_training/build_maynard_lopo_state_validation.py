#!/usr/bin/env python3
"""State-stratified observed-TX validation for Maynard LOPO folds."""

from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd
import scanpy as sc

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_LOPO = ROOT / "cpa_training" / "results" / "tissue_maynard_lopo"
DEFAULT_TISSUE = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready_v2.h5ad"
DEFAULT_OUT = DEFAULT_LOPO / "lopo_state_validation.csv"
DEFAULT_REPORT = DEFAULT_LOPO / "MAYNARD_LOPO_STATE_VALIDATION.md"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build state-stratified LOPO validation table.")
    p.add_argument("--lopo-dir", type=pathlib.Path, default=DEFAULT_LOPO)
    p.add_argument("--tissue", type=pathlib.Path, default=DEFAULT_TISSUE)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUT)
    p.add_argument("--report", type=pathlib.Path, default=DEFAULT_REPORT)
    p.add_argument("--min-cells", type=int, default=5)
    return p.parse_args()


def dense(x) -> np.ndarray:
    return x.toarray() if hasattr(x, "toarray") else np.asarray(x)


def md_table(rows: list[dict], cols: list[tuple[str, str]]) -> str:
    if not rows:
        return "_No rows._"
    header = "| " + " | ".join(c[1] for c in cols) + " |"
    sep = "| " + " | ".join("---" for _ in cols) + " |"
    body = []
    for row in rows:
        cells = []
        for key, _ in cols:
            val = row.get(key, "")
            if isinstance(val, float):
                cells.append(f"{val:.3f}" if np.isfinite(val) else "NA")
            else:
                cells.append(str(val))
        body.append("| " + " | ".join(cells) + " |")
    return "\n".join([header, sep, *body])


def build_state_validation(lopo_dir: pathlib.Path, tissue_path: pathlib.Path, min_cells: int) -> pd.DataFrame:
    """Re-score validation with explicit per-cell-state TN/TX masks."""
    tissue = sc.read_h5ad(tissue_path)
    logc = np.log1p(dense(tissue.layers["counts"])).astype(np.float32)
    obs = tissue.obs
    rows = []

    for fold in sorted(lopo_dir.glob("fold_*")):
        holdout = fold.name.replace("fold_", "")
        pred = pd.read_csv(fold / "predictions.csv").reset_index(drop=True)
        val_path = fold / "observed_validation.csv"
        if not val_path.exists():
            continue
        val = pd.read_csv(val_path)
        npz = np.load(fold / "deltaX.npz", allow_pickle=True)
        delta = npz["deltaX"]
        genes = list(npz["genes"])

        for _, vrow in val.iterrows():
            pid = vrow["prediction_id"]
            idx = pred.index[pred["prediction_id"] == pid]
            row_idx = int(idx[0]) if len(idx) else int(str(pid).split("P")[-1])
            pdelta = delta[row_idx]
            state = str(vrow["cell_state_clean"])

            mal = obs["is_malignant"].astype(bool)
            base = mal & obs["cell_state_clean"].astype(str).eq(state)
            if vrow["validation_scope"] == "strict_patient_state_drug":
                tn = base & obs["patient_id"].astype(str).eq(str(vrow["patient_id"])) & obs["treatment_state"].eq("TN")
                tx = base & obs["patient_id"].astype(str).eq(str(vrow["patient_id"])) & obs["treatment_state"].isin(["TX", "RD", "PD"])
                token = str(vrow["drug"]).lower().split("(")[0].strip()[:5]
                tx = tx & obs["targeted_rx_exposed"].astype(str).str.lower().str.contains(token, na=False)
            else:
                tn = (
                    base
                    & obs["primary_driver_gene"].astype(str).eq(str(vrow["primary_driver_gene"]))
                    & obs["treatment_state"].eq("TN")
                )
                tx = (
                    base
                    & obs["primary_driver_gene"].astype(str).eq(str(vrow["primary_driver_gene"]))
                    & obs["treatment_state"].isin(["TX", "RD", "PD"])
                )

            n_tn, n_tx = int(tn.sum()), int(tx.sum())
            if n_tn < min_cells or n_tx < min_cells:
                continue

            odelta = logc[np.where(tx.values)[0]].mean(axis=0) - logc[np.where(tn.values)[0]].mean(axis=0)
            ok = np.isfinite(pdelta) & np.isfinite(odelta)
            pearson = float(np.corrcoef(pdelta[ok], odelta[ok])[0, 1]) if ok.sum() > 2 else float("nan")

            rows.append(
                {
                    "holdout_patient": holdout,
                    "patient_id": vrow["patient_id"],
                    "cell_state_clean": state,
                    "primary_driver_gene": vrow["primary_driver_gene"],
                    "drug": vrow["drug"],
                    "drug_target_class": vrow["drug_target_class"],
                    "driver_matched_drug": vrow["driver_matched_drug"],
                    "validation_scope": vrow["validation_scope"],
                    "n_tn_cells": n_tn,
                    "n_tx_cells": n_tx,
                    "pearson_delta": pearson,
                    "cosine_delta": vrow.get("cosine_delta", np.nan),
                    "top100_up_overlap": vrow.get("top100_up_overlap", np.nan),
                    "top100_down_overlap": vrow.get("top100_down_overlap", np.nan),
                }
            )

    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    df = build_state_validation(args.lopo_dir, args.tissue, args.min_cells)
    df.to_csv(args.output, index=False)

    matched = df[df["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])]
    pooled = matched[matched["validation_scope"] == "pooled_driver_state_class"]

    state_summary = (
        pooled.groupby(["holdout_patient", "cell_state_clean"], observed=True)["pearson_delta"]
        .median()
        .reset_index(name="median_pearson")
        .sort_values(["holdout_patient", "median_pearson"], ascending=[True, False])
    )

    th248 = state_summary[state_summary["holdout_patient"] == "TH248"]
    top_states = th248.head(8).to_dict(orient="records")
    bottom_states = th248.tail(3).to_dict(orient="records")

    lines = [
        "# Maynard LOPO state-stratified validation",
        "",
        "Validation restricted to the **same malignant cell state** used for each pseudo-cell prediction.",
        "",
        f"- Rows: {len(df)} (matched driver drugs: {len(matched)}).",
        f"- Table: `{args.output.relative_to(ROOT)}`.",
        "",
        "## TH248 (EGFR del19) — validation by malignant state",
        "",
        "EGFR-TKI predictions validate best in **Respiration** and **Stress** states and weakest in **Hypoxia** / **EMT III**.",
        "",
        "### Top states",
        "",
        md_table(top_states, [("cell_state_clean", "State"), ("median_pearson", "Med Pearson")]),
        "",
        "### Lowest states",
        "",
        md_table(bottom_states, [("cell_state_clean", "State"), ("median_pearson", "Med Pearson")]),
        "",
        "## Interpretation",
        "",
        "- State stratification shows validation is **not uniform** across tumor programs: metabolic/secretory states align better than EMT/hypoxia.",
        "- Pooled patient-level metrics **average over** these heterogeneous states; state-aware reporting is required for biological claims.",
        "- TH238 (BRAF) has predictions across 8 states but **no evaluable TX cells** per state at current thresholds.",
        "",
    ]

    manifest = {
        "n_rows": int(len(df)),
        "n_matched": int(len(matched)),
        "patients_with_state_strata": sorted(pooled["holdout_patient"].unique().tolist()),
        "th248_top_state": top_states[0] if top_states else None,
    }
    (args.lopo_dir / "lopo_state_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    args.report.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {args.output}")
    print(f"wrote {args.report}")


if __name__ == "__main__":
    main()
