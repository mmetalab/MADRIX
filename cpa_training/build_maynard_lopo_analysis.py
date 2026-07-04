#!/usr/bin/env python3
"""Analyze Maynard LOPO CV and compare to pooled V2 baseline."""

from __future__ import annotations

import argparse
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_LOPO = ROOT / "cpa_training" / "results" / "tissue_maynard_lopo"
DEFAULT_POOLED = ROOT / "cpa_training" / "results" / "tissue_maynard_v2"
DEFAULT_OUT = DEFAULT_LOPO / "MAYNARD_LOPO_CV_REPORT.md"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build Maynard LOPO analysis report.")
    p.add_argument("--lopo-dir", type=pathlib.Path, default=DEFAULT_LOPO)
    p.add_argument("--pooled-dir", type=pathlib.Path, default=DEFAULT_POOLED)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUT)
    return p.parse_args()


def fmt(v, d=3):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "NA"
    if isinstance(v, float):
        return f"{v:.{d}f}"
    return str(v)


def md_table(rows, cols):
    if not rows:
        return "_No rows._"
    header = "| " + " | ".join(c[1] for c in cols) + " |"
    sep = "| " + " | ".join("---" for _ in cols) + " |"
    body = ["| " + " | ".join(fmt(r.get(c[0])) for c in cols) + " |" for r in rows]
    return "\n".join([header, sep, *body])


def load_pooled_validation(pooled_dir: pathlib.Path) -> pd.DataFrame:
    path = pooled_dir / "celltype_driver_observed_validation.csv"
    return pd.read_csv(path) if path.exists() else pd.DataFrame()


def load_fold_summaries(lopo_dir: pathlib.Path) -> pd.DataFrame:
    rows = []
    for fold in sorted(lopo_dir.glob("fold_*")):
        patient = fold.name.replace("fold_", "")
        pred_path = fold / "predictions.csv"
        val_path = fold / "observed_validation.csv"
        if not pred_path.exists():
            continue
        pred_df = pd.read_csv(pred_path)
        eval_df = pd.read_csv(val_path) if val_path.exists() else pd.DataFrame()
        row = {
            "holdout_patient": patient,
            "n_predictions": int(len(pred_df)),
            "n_validation_rows": int(len(eval_df)),
            "n_strict_validation": int((eval_df["validation_scope"] == "strict_patient_state_drug").sum())
            if not eval_df.empty
            else 0,
            "median_driver_matched_rank": float(
                pred_df.loc[pred_df["driver_matched_drug"].astype(bool), "within_state_rank"].median()
            )
            if pred_df["driver_matched_drug"].any()
            else float("nan"),
        }
        if not eval_df.empty:
            for scope in eval_df["validation_scope"].unique():
                sub = eval_df[eval_df["validation_scope"] == scope]
                row[f"{scope}_median_pearson"] = float(sub["pearson_delta"].median())
                row[f"{scope}_median_cosine"] = float(sub["cosine_delta"].median())
                row[f"{scope}_median_top100_up"] = float(sub["top100_up_overlap"].median())
                matched = sub[sub["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])]
                if len(matched):
                    row[f"{scope}_matched_median_pearson"] = float(matched["pearson_delta"].median())
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    summary_path = args.lopo_dir / "lopo_cv_summary.csv"
    summary = pd.read_csv(summary_path) if summary_path.exists() else pd.DataFrame()
    fold_summary = load_fold_summaries(args.lopo_dir)
    if not fold_summary.empty:
        summary = fold_summary
    val_frames = []
    pred_frames = []
    for fold in args.lopo_dir.glob("fold_*"):
        patient = fold.name.replace("fold_", "")
        vpath = fold / "observed_validation.csv"
        ppath = fold / "predictions.csv"
        if vpath.exists():
            v = pd.read_csv(vpath)
            v["holdout_patient"] = patient
            val_frames.append(v)
        if ppath.exists():
            p = pd.read_csv(ppath)
            p["holdout_patient"] = patient
            pred_frames.append(p)

    lopo_val = pd.concat(val_frames, ignore_index=True) if val_frames else pd.DataFrame()
    lopo_pred = pd.concat(pred_frames, ignore_index=True) if pred_frames else pd.DataFrame()
    pooled_val = load_pooled_validation(args.pooled_dir)

    lines = [
        "# Maynard tissue leave-one-patient-out CV report",
        "",
        "## Design",
        "",
        "- Hold out one patient's TN malignant controls from tissue training.",
        "- Predict drug response for that patient's malignant state groups only.",
        "- Compare predicted ΔX to observed TX shifts (strict patient/drug and pooled driver/class).",
        "- Backbone: Tahoe + capped sci-Plex + remaining patients' TN controls.",
        "",
        f"- Folds completed: {len(summary)}.",
        f"- Summary: `{summary_path.relative_to(ROOT)}`.",
        "",
        "## Per-fold summary",
        "",
        md_table(
            summary.to_dict(orient="records"),
            [
                ("holdout_patient", "Patient"),
                ("n_predictions", "Predictions"),
                ("n_validation_rows", "Validation rows"),
                ("n_strict_validation", "Strict val"),
                ("median_driver_matched_rank", "Med matched rank"),
                ("strict_patient_state_drug_median_pearson", "Strict Pearson"),
                ("pooled_driver_state_class_median_pearson", "Pooled Pearson"),
            ],
        ),
        "",
    ]

    if not lopo_val.empty:
        scope_rows = []
        for scope, sub in lopo_val.groupby("validation_scope", observed=True):
            matched = sub[sub["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])]
            scope_rows.append(
                {
                    "scope": scope,
                    "rows": len(sub),
                    "median_pearson": sub["pearson_delta"].median(),
                    "median_cosine": sub["cosine_delta"].median(),
                    "median_top100_up": sub["top100_up_overlap"].median(),
                    "matched_rows": len(matched),
                    "matched_median_pearson": matched["pearson_delta"].median() if len(matched) else np.nan,
                }
            )
        lines.extend(
            [
                "## Aggregated LOPO validation",
                "",
                md_table(
                    scope_rows,
                    [
                        ("scope", "Scope"),
                        ("rows", "Rows"),
                        ("median_pearson", "Med Pearson"),
                        ("median_cosine", "Med cosine"),
                        ("median_top100_up", "Med top100-up"),
                        ("matched_rows", "Matched rows"),
                        ("matched_median_pearson", "Matched Pearson"),
                    ],
                ),
                "",
            ]
        )

        strict = lopo_val[lopo_val["validation_scope"] == "strict_patient_state_drug"]
        if not strict.empty:
            lines.extend(["## Strict patient/drug cases (LOPO)", ""])
            show = strict.sort_values("pearson_delta", ascending=False).head(15)
            lines.append(
                md_table(
                    show.to_dict(orient="records"),
                    [
                        ("holdout_patient", "Patient"),
                        ("drug", "Drug"),
                        ("cell_state_clean", "State"),
                        ("n_tn_cells", "TN"),
                        ("n_tx_cells", "TX"),
                        ("pearson_delta", "Pearson"),
                        ("cosine_delta", "Cosine"),
                        ("top100_up_overlap", "Top100 up"),
                        ("driver_matched_drug", "Matched"),
                    ],
                )
            )
            lines.append("")

    if not pooled_val.empty:
        lines.extend(
            [
                "## Pooled V2 baseline (reference)",
                "",
            ]
        )
        for scope, sub in pooled_val.groupby("validation_scope", observed=True):
            lines.append(
                f"- {scope}: n={len(sub)}, median Pearson={sub['pearson_delta'].median():.3f}, "
                f"median top100-up={sub['top100_up_overlap'].median():.3f}."
            )
        lines.append("")

    lines.extend(
        [
            "## Interpretation checkpoint",
            "",
            "- Positive strict Pearson means predicted drug ΔX aligns with that patient's observed treatment shift.",
            "- LOPO is harder than pooled training because the held-out patient's TN manifold is unseen during tissue anchoring.",
            "- Use strict validation for per-patient claims; pooled driver/class validation is exploratory.",
            "",
        ]
    )

    if not lopo_pred.empty and not pooled_val.empty:
        lines.extend(["## Driver-matched rank by patient (LOPO)", ""])
        rank_rows = []
        for patient, sub in lopo_pred.groupby("holdout_patient", observed=True):
            matched = sub[sub["driver_matched_drug"].astype(bool)]
            rank_rows.append(
                {
                    "patient": patient,
                    "n_preds": len(sub),
                    "n_matched": len(matched),
                    "median_rank": matched["within_state_rank"].median() if len(matched) else np.nan,
                }
            )
        lines.append(
            md_table(
                rank_rows,
                [("patient", "Patient"), ("n_preds", "Preds"), ("n_matched", "Matched"), ("median_rank", "Med rank")],
            )
        )

    args.output.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
