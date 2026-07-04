#!/usr/bin/env python3
"""Build the Tahoe-15 few-shot CV markdown report."""

from __future__ import annotations

import argparse
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "cpa_training" / "results" / "tahoe15_fewshot_cv.csv"
FALLBACK_INPUT = ROOT / "cpa_training" / "results" / "phase2_fewshot.csv"
DEFAULT_OUTPUT = ROOT / "cpa_training" / "TAHOE_15LINE_CV_REPORT.md"
DEFAULT_ADATA = ROOT / "datasets" / "tahoe_lung_full.h5ad"
CONTROL = "DMSO_TF"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build TAHOE_15LINE_CV_REPORT.md.")
    p.add_argument("--input", type=pathlib.Path, default=DEFAULT_INPUT)
    p.add_argument("--fallback-input", type=pathlib.Path, default=FALLBACK_INPUT)
    p.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUTPUT)
    p.add_argument("--adata", type=pathlib.Path, default=DEFAULT_ADATA)
    p.add_argument("--min-control-cells", type=int, default=5)
    p.add_argument("--min-drug-cells", type=int, default=5)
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
    body = []
    for row in rows:
        body.append("| " + " | ".join(fmt(row.get(key)) for key, _ in columns) + " |")
    return "\n".join([header, sep, *body])


def load_results(input_path: pathlib.Path, fallback_path: pathlib.Path):
    from plot_tahoe15_cv_figures import cv_is_paired

    if input_path.exists():
        df = pd.read_csv(input_path)
        if "target_line" not in df.columns and "test_line" in df.columns:
            df = df.rename(columns={"test_line": "target_line"})
        if cv_is_paired(df):
            return df, input_path, "all-target CV"
        if fallback_path.exists():
            fb = pd.read_csv(fallback_path)
            if "target_line" not in fb.columns and "test_line" in fb.columns:
                fb = fb.rename(columns={"test_line": "target_line"})
            combined = pd.concat([df, fb], ignore_index=True)
            combined = combined.drop_duplicates(
                subset=["target_line", "drug", "model", "seed"],
                keep="first",
            )
            if cv_is_paired(combined):
                return combined, input_path, "partial all-target CV + fallback merge"
        if not df.empty:
            return df, input_path, "partial all-target CV"
    if fallback_path.exists():
        source = fallback_path
        source_kind = "partial four-target fallback"
    else:
        raise FileNotFoundError(f"No result CSV found at {input_path} or {fallback_path}")

    df = pd.read_csv(source)
    if "target_line" not in df.columns and "test_line" in df.columns:
        df = df.rename(columns={"test_line": "target_line"})
    required = {"target_line", "drug", "model", "r2_mean", "r2_lfc"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{source} is missing required columns: {sorted(missing)}")
    return df, source, source_kind


def expected_targets(adata_path: pathlib.Path, min_control_cells: int, min_drug_cells: int) -> list[str]:
    if not adata_path.exists():
        return []
    try:
        import scanpy as sc

        adata = sc.read_h5ad(adata_path, backed="r")
        obs = adata.obs[["cell_name", "drug"]].copy()
    except Exception:
        return []

    obs["cell_name"] = obs["cell_name"].astype(str)
    obs["drug"] = obs["drug"].astype(str)
    counts = obs.groupby(["cell_name", "drug"], observed=True).size()
    targets = []
    for line in sorted(obs["cell_name"].unique()):
        if (line, CONTROL) not in counts or counts.loc[(line, CONTROL)] < min_control_cells:
            continue
        line_counts = counts.loc[line]
        n_drugs = int(((line_counts.index != CONTROL) & (line_counts >= min_drug_cells)).sum())
        if n_drugs > 0:
            targets.append(line)
    return targets


def model_summary(df: pd.DataFrame) -> list[dict]:
    metric_cols = ["r2_mean", "r2_lfc", "pearson_lfc", "true_lfc_mean_abs", "elapsed_train_min"]
    rows = []
    for model, sub in df.groupby("model", observed=True):
        row = {
            "model": model,
            "targets": int(sub["target_line"].nunique()),
            "conditions": int(sub[["target_line", "drug"]].drop_duplicates().shape[0]),
        }
        for col in metric_cols:
            if col in sub.columns:
                row[f"median_{col}"] = float(sub[col].median())
        rows.append(row)
    return sorted(rows, key=lambda r: r["model"])


def paired_delta(df: pd.DataFrame):
    pivot = df.pivot_table(
        index=["target_line", "drug"],
        columns="model",
        values="r2_lfc",
        aggfunc="median",
    )
    if not {"free", "mutation"}.issubset(pivot.columns):
        return None, []
    paired = pivot.dropna(subset=["free", "mutation"]).copy()
    paired["delta_mutation_minus_free"] = paired["mutation"] - paired["free"]
    paired = paired.reset_index()

    line_rows = []
    mean_pivot = df.pivot_table(
        index="target_line",
        columns="model",
        values="r2_mean",
        aggfunc="median",
    )
    lfc_pivot = df.pivot_table(
        index="target_line",
        columns="model",
        values="r2_lfc",
        aggfunc="median",
    )
    for line in sorted(paired["target_line"].unique()):
        line_paired = paired[paired["target_line"] == line]
        line_rows.append(
            {
                "target_line": line,
                "paired_conditions": int(len(line_paired)),
                "free_r2_lfc": float(lfc_pivot.loc[line, "free"]),
                "mutation_r2_lfc": float(lfc_pivot.loc[line, "mutation"]),
                "delta_r2_lfc": float(lfc_pivot.loc[line, "mutation"] - lfc_pivot.loc[line, "free"]),
                "free_r2_mean": float(mean_pivot.loc[line, "free"]),
                "mutation_r2_mean": float(mean_pivot.loc[line, "mutation"]),
                "mutation_win_fraction": float(
                    (line_paired["mutation"] > line_paired["free"]).mean()
                ),
            }
        )
    line_rows = sorted(line_rows, key=lambda r: r["delta_r2_lfc"], reverse=True)
    return paired, line_rows


def missing_pairs(df: pd.DataFrame, expected: list[str]) -> list[dict]:
    if not expected:
        expected = sorted(df["target_line"].unique())
    present = set(zip(df["target_line"], df["model"]))
    rows = []
    for target in expected:
        for model in ["free", "mutation"]:
            if (target, model) not in present:
                rows.append({"target_line": target, "model": model})
    return rows


def build_markdown(df: pd.DataFrame, source: pathlib.Path, source_kind: str, expected: list[str]) -> str:
    paired, line_rows = paired_delta(df)
    missing = missing_pairs(df, expected)
    status = "complete" if expected and not missing else "partial"
    targets_done = sorted(df["target_line"].unique())
    modes_done = sorted(df["model"].unique())

    lines = [
        "# Tahoe-15 all-target few-shot CV report",
        "",
        "## Status",
        "",
        f"- Status: **{status}**.",
        f"- Result source: `{source.relative_to(ROOT)}` ({source_kind}).",
        f"- Expected evaluable target lines: {len(expected) if expected else 'unknown'}.",
        f"- Completed target lines in CSV: {len(targets_done)}.",
        f"- Completed model arms in CSV: {', '.join(modes_done)}.",
        f"- Rows: {len(df):,}.",
        "- Evaluable target rule: at least 5 DMSO/control cells and at least one drug condition with at least 5 cells.",
        "- Note: the current Tahoe-15 h5ad contains NCI-H460, but it is excluded from CV because it lacks enough controls.",
        "",
    ]

    if source_kind != "all-target CV":
        lines.extend(
            [
                "This report is currently seeded from the earlier four-target few-shot run.",
                "Run the all-target script below to replace it with the full Tahoe-15 CV result.",
                "",
            ]
        )

    lines.extend(
        [
            "## How to run",
            "",
            "```bash",
            "python cpa_training/run_tahoe15_fewshot_cv.py \\",
            "  --targets all \\",
            "  --modes free,mutation \\",
            "  --epochs 80 \\",
            "  --batch-size 512",
            "",
            "python cpa_training/build_tahoe15_cv_report.py",
            "```",
            "",
            "## Overall model summary",
            "",
            md_table(
                model_summary(df),
                [
                    ("model", "Model"),
                    ("targets", "Targets"),
                    ("conditions", "Conditions"),
                    ("median_r2_mean", "Median R2 mean"),
                    ("median_r2_lfc", "Median R2 logFC"),
                    ("median_pearson_lfc", "Median Pearson logFC"),
                    ("median_true_lfc_mean_abs", "Median true abs logFC"),
                    ("median_elapsed_train_min", "Median train min"),
                ],
            ),
            "",
        ]
    )

    if paired is not None and not paired.empty:
        lines.extend(
            [
                "## Mutation-aware benefit",
                "",
                f"- Paired target-drug conditions: {len(paired):,}.",
                f"- Median delta R2 logFC (mutation - free): "
                f"{paired['delta_mutation_minus_free'].median():.3f}.",
                f"- Fraction of paired conditions where mutation > free: "
                f"{(paired['mutation'] > paired['free']).mean():.3f}.",
                "",
                md_table(
                    line_rows,
                    [
                        ("target_line", "Target line"),
                        ("paired_conditions", "Paired conditions"),
                        ("free_r2_lfc", "Free R2 logFC"),
                        ("mutation_r2_lfc", "Mutation R2 logFC"),
                        ("delta_r2_lfc", "Delta"),
                        ("free_r2_mean", "Free R2 mean"),
                        ("mutation_r2_mean", "Mutation R2 mean"),
                        ("mutation_win_fraction", "Mutation win frac"),
                    ],
                ),
                "",
            ]
        )

    lines.extend(
        [
            "## Missing target/model pairs",
            "",
            md_table(missing, [("target_line", "Target line"), ("model", "Model")]),
            "",
            "## Interpretation checkpoint",
            "",
            "Use this report as the canonical Tahoe-15 CV dashboard. The key paper claim should be based on paired target-drug comparisons: whether `MutationEmbedding` improves held-out target-line drug effects relative to a free cell-line embedding when only target controls are observed.",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    args = parse_args()
    df, source, source_kind = load_results(args.input, args.fallback_input)
    expected = expected_targets(args.adata, args.min_control_cells, args.min_drug_cells)
    markdown = build_markdown(df, source, source_kind, expected)
    args.output.write_text(markdown, encoding="utf-8")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
