#!/usr/bin/env python3
"""Build Cell-style V2 figures for Maynard driver/cell-state predictions."""

from __future__ import annotations

import argparse
import pathlib
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_RESULT = ROOT / "madrix" / "results" / "tissue_maynard_v2"
from figure_registry import MAIN_DIR as DEFAULT_OUTDIR


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot Maynard V2 Cell-style figures.")
    p.add_argument("--result-dir", type=pathlib.Path, default=DEFAULT_RESULT)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="sec3c_maynard_driver")
    return p.parse_args()


def short_label(value: object, max_len: int = 22) -> str:
    text = re.sub(r"\s*\([^)]*\)", "", str(value))
    text = text.replace("Interferon/MHC-II", "IFN/MHC")
    text = text.replace("Cell Cycle", "Cycle")
    text = text.replace("Protein maturation", "Protein mat.")
    text = re.sub(r"\s+", " ", text).strip()
    return text if len(text) <= max_len else text[: max_len - 1] + "."


def driver_class_label(value: object) -> str:
    text = str(value)
    if " | " not in text:
        return short_label(text, 18)
    driver, drug_class = text.split(" | ", 1)
    drug_class = drug_class.replace("_", "/")
    drug_class = drug_class.replace("ALK/ROS1/TKI", "ALK/ROS1")
    drug_class = drug_class.replace("ERBB2/EGFR/TKI", "ERBB2/EGFR")
    drug_class = drug_class.replace("EGFR/TKI", "EGFR TKI")
    drug_class = drug_class.replace("BRAF/MEK", "BRAF/MEK")
    drug_class = drug_class.replace("KRAS/G12C", "KRAS G12C")
    return f"{driver}\n{short_label(drug_class, 12)}"


def validation_scope_label(value: object) -> str:
    text = str(value)
    if text == "pooled_driver_state_class":
        return "Pooled\nstate/class"
    if text == "strict_patient_state_drug":
        return "Strict\npatient/drug"
    return short_label(text, 18)


def read_csv(path: pathlib.Path) -> pd.DataFrame:
    return pd.read_csv(path) if path.exists() else pd.DataFrame()


def plot_support(ax, support: pd.DataFrame) -> None:
    if support.empty:
        ax.text(0.5, 0.5, "Support pending", ha="center", va="center")
        ax.set_axis_off()
        return
    keep = support[support["n_tn_cells"] >= 8].copy()
    states = keep.groupby("cell_state_clean", observed=True)["n_tn_cells"].sum().sort_values(ascending=False).head(10).index
    mat = (
        keep[keep["cell_state_clean"].isin(states)]
        .pivot_table(index="primary_driver_gene", columns="cell_state_clean", values="n_tn_cells", aggfunc="sum", fill_value=0)
        .sort_index()
    )
    im = ax.imshow(mat.values, aspect="auto", cmap="Blues")
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels([short_label(x, 16) for x in mat.columns], rotation=55, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels(mat.index)
    ax.set_title("TN malignant support")
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("Cells")


def plot_driver_match(ax, pred: pd.DataFrame) -> None:
    if pred.empty or "driver_matched_drug" not in pred:
        ax.text(0.5, 0.5, "Predictions pending", ha="center", va="center")
        ax.set_axis_off()
        return
    pred = pred.copy()
    pred["driver_matched_drug"] = pred["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])
    rows = []
    for driver, sub in pred.groupby("primary_driver_gene", observed=True):
        matched = sub[sub["driver_matched_drug"]]
        unmatched = sub[~sub["driver_matched_drug"]]
        if matched.empty:
            continue
        rows.append(
            {
                "driver": driver,
                "matched": matched["response_score"].median(),
                "unmatched": unmatched["response_score"].median() if len(unmatched) else np.nan,
            }
        )
    df = pd.DataFrame(rows).sort_values("matched", ascending=True)
    if df.empty:
        ax.text(0.5, 0.5, "No driver-matched drugs", ha="center", va="center")
        ax.set_axis_off()
        return
    y = np.arange(len(df))
    ax.barh(y - 0.17, df["matched"], height=0.32, color=OKABE_ITO["orange"], label="Matched")
    ax.barh(y + 0.17, df["unmatched"], height=0.32, color=OKABE_ITO["sky_blue"], label="Other")
    ax.set_yticks(y)
    ax.set_yticklabels(df["driver"])
    ax.set_xlabel("Median predicted delta L2")
    ax.set_title("Driver-matched drug ranking")
    ax.legend(frameon=False, loc="lower right")


def plot_programs(ax, pred: pd.DataFrame) -> None:
    program_cols = [c for c in pred.columns if c.startswith("program_")]
    if pred.empty or not program_cols:
        ax.text(0.5, 0.5, "Program scores pending", ha="center", va="center")
        ax.set_axis_off()
        return
    sub = pred[pred["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])].copy()
    if sub.empty:
        sub = pred.copy()
    sub["driver_class"] = sub["primary_driver_gene"].astype(str) + " | " + sub["drug_target_class"].astype(str)
    groups = sub.groupby("driver_class", observed=True)[program_cols].median()
    groups = groups.loc[groups.abs().sum(axis=1).sort_values(ascending=False).head(8).index]
    mat = groups.T
    im = ax.imshow(mat.values, aspect="auto", cmap="coolwarm", vmin=-np.nanmax(np.abs(mat.values)), vmax=np.nanmax(np.abs(mat.values)))
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels([driver_class_label(x) for x in mat.columns], rotation=45, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels([c.replace("program_", "").replace("_", "/") for c in mat.index])
    ax.set_title("Predicted gene-program deltas")
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("Mean signed delta")


def plot_validation(ax, eval_df: pd.DataFrame) -> None:
    if eval_df.empty:
        ax.text(0.5, 0.5, "Observed TX validation pending", ha="center", va="center")
        ax.set_axis_off()
        return
    metrics = (
        eval_df.groupby("validation_scope", observed=True)[["pearson_delta", "cosine_delta", "top100_up_overlap"]]
        .median()
        .reset_index()
    )
    x = np.arange(len(metrics))
    width = 0.25
    ax.bar(x - width, metrics["pearson_delta"], width=width, color=OKABE_ITO["blue"], label="Pearson")
    ax.bar(x, metrics["cosine_delta"], width=width, color=OKABE_ITO["green"], label="Cosine")
    ax.bar(x + width, metrics["top100_up_overlap"], width=width, color=OKABE_ITO["reddish_purple"], label="Top100 up")
    ax.set_xticks(x)
    ax.set_xticklabels([validation_scope_label(x) for x in metrics["validation_scope"]], rotation=0, ha="center")
    ax.set_ylim(bottom=min(0, metrics[["pearson_delta", "cosine_delta", "top100_up_overlap"]].min().min() - 0.05))
    ax.set_title("Observed TX alignment")
    ax.legend(frameon=False, loc="best")


def main() -> None:
    import warnings

    warnings.warn(
        "plot_maynard_tissue_v2_figures.py is deprecated; use figures/sec3c_maynard_driver.py",
        DeprecationWarning,
        stacklevel=1,
    )
    args = parse_args()
    set_cell_style()
    support = read_csv(args.result_dir / "celltype_driver_support.csv")
    pred = read_csv(args.result_dir / "celltype_driver_predictions.csv")
    eval_df = read_csv(args.result_dir / "celltype_driver_observed_validation.csv")

    fig, axes = plt.subplots(
        2,
        2,
        figsize=cell_figsize("full", height_mm=185),
        gridspec_kw={"height_ratios": [1.0, 1.1], "width_ratios": [1.05, 1.0]},
    )
    ax = axes.ravel()
    plot_support(ax[0], support)
    plot_driver_match(ax[1], pred)
    plot_programs(ax[2], pred)
    plot_validation(ax[3], eval_df)
    for axis, label in zip(ax, "ABCD"):
        panel_label(axis, label)
    fig.subplots_adjust(left=0.16, right=0.98, bottom=0.18, top=0.94, wspace=0.72, hspace=0.82)
    paths = save_cell_figure(fig, args.stem, args.outdir)
    for path in paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
