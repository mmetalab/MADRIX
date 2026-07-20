#!/usr/bin/env python3
"""Aggregate headline and per-act modeling metrics into results/modeling_summary.csv."""

from __future__ import annotations

import argparse
import pathlib
import sys

sys.dont_write_bytecode = True

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
MADRIX = ROOT / "madrix"
sys.path.insert(0, str(MADRIX))

from figures.data_loaders import (  # noqa: E402
    compute_snapshot_metrics,
    load_lopo_summary,
    load_metrics_top20,
    load_ood_screen,
    load_perline,
    load_tahoe_cv,
    paired_tahoe_cv_drug_only,
)
from figures.metrics_contract import CANONICAL  # noqa: E402

RESULTS = MADRIX / "results"
OUT = RESULTS / "modeling_summary.csv"


def headline_rows(metrics: dict[str, float | int]) -> list[dict]:
    rows = []
    for key, canonical in CANONICAL.items():
        actual = metrics.get(key)
        if actual is None:
            continue
        if isinstance(canonical, int):
            status = "OK" if int(actual) == canonical else "DRIFT"
            delta = int(actual) - canonical
        else:
            delta = float(actual) - float(canonical)
            status = "OK" if abs(delta) <= 0.02 else "DRIFT"
        rows.append(
            {
                "section": "headline",
                "act": "all",
                "metric": key,
                "value": actual,
                "canonical": canonical,
                "delta": delta,
                "status": status,
            }
        )
    extra = [
        ("perline_positive_lines", metrics.get("perline_positive_lines"), metrics.get("perline_evaluable_lines")),
        ("a549_perline_median", metrics.get("a549_perline_median"), None),
        ("transfer_offdiag_logfc_median", metrics.get("transfer_offdiag_logfc_median"), None),
    ]
    for key, val, _ in extra:
        if val is not None and key not in CANONICAL:
            rows.append(
                {
                    "section": "headline",
                    "act": "all",
                    "metric": key,
                    "value": val,
                    "canonical": "",
                    "delta": "",
                    "status": "",
                }
            )
    return rows


def act1_split_rows() -> list[dict]:
    m = load_metrics_top20()
    rows = []
    for split in ["train", "valid", "ood"]:
        sub = m[m["split"] == split]
        rows.append(
            {
                "section": "act1_split",
                "act": "1_chemistry",
                "metric": f"{split}_median_r2_mean",
                "value": float(sub["r2_mean_deg"].median()),
                "canonical": "",
                "delta": "",
                "status": "",
            }
        )
        rows.append(
            {
                "section": "act1_split",
                "act": "1_chemistry",
                "metric": f"{split}_median_r2_logfc",
                "value": float(sub["r2_mean_lfc_deg"].median()),
                "canonical": "",
                "delta": "",
                "status": "",
            }
        )
    screen = load_ood_screen()
    rows.append(
        {
            "section": "act1_ood_screen",
            "act": "1_chemistry",
            "metric": "ood_effect_magnitude_pearson_r",
            "value": float(screen["true_mag"].corr(screen["pred_mag"])),
            "canonical": CANONICAL["ood_effect_magnitude_pearson_r"],
            "delta": "",
            "status": "",
        }
    )
    morgan_path = RESULTS / "sciplex_morgan_summary.csv"
    if morgan_path.exists():
        morgan_med = float(pd.read_csv(morgan_path)["ood_median_r2_logfc"].iloc[0])
        rows.append(
            {
                "section": "act1_ablation",
                "act": "1_chemistry",
                "metric": "sci_plex_morgan_ood_logfc_median",
                "value": morgan_med,
                "canonical": CANONICAL.get("sci_plex_morgan_ood_logfc_median", ""),
                "delta": "",
                "status": "",
            }
        )
    return rows


def act2_rows() -> list[dict]:
    perline = load_perline()
    med = perline.groupby("line", observed=True)["r2_lfc"].median()
    rows = []
    for line, val in med.sort_values(ascending=False).items():
        rows.append(
            {
                "section": "act2_perline",
                "act": "2_genotype",
                "metric": f"perline_median_r2_logfc_{line}",
                "value": float(val),
                "canonical": "",
                "delta": "",
                "status": "positive" if val > 0 else "negative",
            }
        )
    paired = paired_tahoe_cv_drug_only()
    rows.append(
        {
            "section": "act2_fewshot",
            "act": "2_genotype",
            "metric": "mutation_win_rate_pct",
            "value": float(100 * (paired["delta"] > 0).mean()),
            "canonical": CANONICAL["tahoe_mutation_win_percent"],
            "delta": "",
            "status": "",
        }
    )
    rows.append(
        {
            "section": "act2_fewshot",
            "act": "2_genotype",
            "metric": "median_delta_r2_logfc",
            "value": float(paired["delta"].median()),
            "canonical": CANONICAL["tahoe_median_delta_r2_logfc"],
            "delta": "",
            "status": "",
        }
    )
    return rows


def act3_rows() -> list[dict]:
    lopo = load_lopo_summary()
    rows = []
    for _, r in lopo.iterrows():
        patient = r["holdout_patient"]
        pearson = r.get("pooled_driver_state_class_median_pearson")
        if pd.notna(pearson):
            rows.append(
                {
                    "section": "act3_lopo_fold",
                    "act": "3_tissue",
                    "metric": f"lopo_pearson_{patient}",
                    "value": float(pearson),
                    "canonical": "",
                    "delta": "",
                    "status": "positive" if float(pearson) > 0 else "negative",
                }
            )
    return rows


def build_summary() -> pd.DataFrame:
    metrics = compute_snapshot_metrics()
    rows = headline_rows(metrics) + act1_split_rows() + act2_rows() + act3_rows()
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Write madrix/results/modeling_summary.csv")
    parser.add_argument("--out", type=pathlib.Path, default=OUT)
    args = parser.parse_args()
    df = build_summary()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False)
    print(f"wrote {args.out} ({len(df)} rows)")


if __name__ == "__main__":
    main()
