#!/usr/bin/env python3
"""Build an expanded Maynard V2 observed-TX validation report."""

from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_RESULT = ROOT / "madrix" / "results" / "tissue_maynard_v2"
DEFAULT_OUT = DEFAULT_RESULT / "TISSUE_MAYNARD_V2_VALIDATION_REPORT.md"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build Maynard V2 validation report.")
    p.add_argument("--result-dir", type=pathlib.Path, default=DEFAULT_RESULT)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUT)
    return p.parse_args()


def fmt(value, digits: int = 3) -> str:
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except TypeError:
        pass
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, (float, np.floating)):
        return f"{float(value):.{digits}f}"
    return str(value)


def md_table(rows: list[dict], columns: list[tuple[str, str]]) -> str:
    if not rows:
        return "_No rows._"
    header = "| " + " | ".join(label for _, label in columns) + " |"
    sep = "| " + " | ".join("---" for _ in columns) + " |"
    body = ["| " + " | ".join(fmt(row.get(key)) for key, _ in columns) + " |" for row in rows]
    return "\n".join([header, sep, *body])


def load_required(path: pathlib.Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path)


def summarize_validation(eval_df: pd.DataFrame) -> list[dict]:
    rows = []
    for scope, sub in eval_df.groupby("validation_scope", observed=True):
        rows.append(
            {
                "validation_scope": scope,
                "rows": int(len(sub)),
                "median_pearson": float(sub["pearson_delta"].median()) if "pearson_delta" in sub else np.nan,
                "median_cosine": float(sub["cosine_delta"].median()) if "cosine_delta" in sub else np.nan,
                "median_top100_up": float(sub["top100_up_overlap"].median())
                if "top100_up_overlap" in sub
                else np.nan,
                "median_top100_down": float(sub["top100_down_overlap"].median())
                if "top100_down_overlap" in sub
                else np.nan,
                "median_tx_cells": float(sub["n_tx_cells"].median()) if "n_tx_cells" in sub else np.nan,
            }
        )
    return rows


def summarize_driver_matches(pred_df: pd.DataFrame) -> list[dict]:
    matched = pred_df[pred_df["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])]
    if matched.empty:
        return []
    rows = []
    for driver, sub in matched.groupby("primary_driver_gene", observed=True):
        rows.append(
            {
                "driver": driver,
                "rows": int(len(sub)),
                "median_rank": float(sub["within_state_rank"].median()),
                "top10_fraction": float((sub["within_state_rank"] <= 10).mean()),
            }
        )
    return sorted(rows, key=lambda r: r["median_rank"])


def summarize_states(support_df: pd.DataFrame) -> list[dict]:
    if support_df.empty:
        return []
    rows = []
    for state, sub in support_df.groupby("cell_state_clean", observed=True):
        rows.append(
            {
                "cell_state": state,
                "groups": int(len(sub)),
                "median_tn_cells": float(sub["n_tn_cells"].median()),
                "low_support_groups": int((sub["n_tn_cells"] < 20).sum()),
            }
        )
    return sorted(rows, key=lambda r: r["median_tn_cells"], reverse=True)[:12]


def build_markdown(result_dir: pathlib.Path) -> str:
    pred = load_required(result_dir / "celltype_driver_predictions.csv")
    eval_df = load_required(result_dir / "celltype_driver_observed_validation.csv")
    support = load_required(result_dir / "celltype_driver_support.csv")
    driver_summary = load_required(result_dir / "driver_matched_rank_summary.csv")
    manifest = {}
    manifest_path = result_dir / "tissue_v2_run_manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())

    lines = [
        "# Maynard V2 observed TX validation report",
        "",
        "## Run summary",
        "",
        f"- Predictions: {len(pred):,}",
        f"- Observed validation rows: {len(eval_df):,}",
        f"- Validation scopes: {', '.join(sorted(eval_df['validation_scope'].astype(str).unique()))}",
        f"- Malignant states predicted: {pred['cell_state_clean'].nunique()}",
        f"- Driver-matched prediction rows: {int(pred['driver_matched_drug'].astype(str).str.lower().isin(['true', '1']).sum())}",
        "",
    ]
    if manifest:
        lines.extend(
            [
                f"- Model directory: `{manifest.get('model_dir', '')}`",
                f"- SciPlex harmonized cells: {manifest.get('sciplex_cells', 'n/a')}",
                "",
            ]
        )

    lines.extend(
        [
            "## Validation scope summary",
            "",
            md_table(
                summarize_validation(eval_df),
                [
                    ("validation_scope", "Scope"),
                    ("rows", "Rows"),
                    ("median_pearson", "Median Pearson"),
                    ("median_cosine", "Median cosine"),
                    ("median_top100_up", "Median top100-up"),
                    ("median_top100_down", "Median top100-down"),
                    ("median_tx_cells", "Median TX cells"),
                ],
            ),
            "",
            "## Driver-matched drug ranking",
            "",
            md_table(
                summarize_driver_matches(pred),
                [
                    ("driver", "Driver"),
                    ("rows", "Rows"),
                    ("median_rank", "Median rank"),
                    ("top10_fraction", "Top-10 fraction"),
                ],
            ),
            "",
            "## Baseline support by malignant state",
            "",
            md_table(
                summarize_states(support),
                [
                    ("cell_state", "Cell state"),
                    ("groups", "Groups"),
                    ("median_tn_cells", "Median TN cells"),
                    ("low_support_groups", "Low-support groups"),
                ],
            ),
            "",
            "## Driver summary table",
            "",
            md_table(
                driver_summary.head(15).to_dict(orient="records"),
                [(c, c) for c in driver_summary.columns[: min(6, len(driver_summary.columns))]],
            ),
            "",
            "## Interpretation checkpoint",
            "",
            "Observed TX validation is program-level and cohort/state scoped. Negative or weak ranks should be read as limited transfer under sparse patient treatment overlap, not as per-cell ground-truth failure.",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    args = parse_args()
    markdown = build_markdown(args.result_dir)
    args.output.write_text(markdown, encoding="utf-8")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
