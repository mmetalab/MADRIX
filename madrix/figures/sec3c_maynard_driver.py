#!/usr/bin/env python3
"""Figure 6 — driver × state biological interpretation."""

from __future__ import annotations

import pathlib
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import MAIN_DIR
from figures.data_loaders import compute_snapshot_metrics, load_v2_predictions, load_v2_support, load_v2_validation
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline

STEM = "sec3c_maynard_driver"


def _short_label(value: object, max_len: int = 22) -> str:
    text = re.sub(r"\s*\([^)]*\)", "", str(value))
    text = text.replace("Interferon/MHC-II", "IFN/MHC").replace("Cell Cycle", "Cycle")
    text = text.replace("Protein maturation", "Protein mat.")
    text = re.sub(r"\s+", " ", text).strip()
    return text if len(text) <= max_len else text[: max_len - 1] + "."


def _driver_class_label(value: object) -> str:
    text = str(value)
    if " | " not in text:
        return _short_label(text, 18)
    driver, drug_class = text.split(" | ", 1)
    drug_class = drug_class.replace("_", "/").replace("ALK/ROS1/TKI", "ALK/ROS1")
    drug_class = drug_class.replace("ERBB2/EGFR/TKI", "ERBB2/EGFR").replace("EGFR/TKI", "EGFR TKI")
    return f"{driver}\n{_short_label(drug_class, 12)}"


def _scope_label(value: object) -> str:
    if str(value) == "pooled_driver_state_class":
        return "Pooled\nstate/class"
    if str(value) == "strict_patient_state_drug":
        return "Strict\npatient/drug"
    return _short_label(value, 18)


def _plot_support(ax, support: pd.DataFrame) -> None:
    keep = support[support["n_tn_cells"] >= 8].copy()
    states = keep.groupby("cell_state_clean", observed=True)["n_tn_cells"].sum().sort_values(ascending=False).head(10).index
    mat = (
        keep[keep["cell_state_clean"].isin(states)]
        .pivot_table(index="primary_driver_gene", columns="cell_state_clean", values="n_tn_cells", aggfunc="sum", fill_value=0)
        .sort_index()
    )
    im = ax.imshow(mat.values, aspect="auto", cmap="Blues")
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels([_short_label(x, 16) for x in mat.columns], rotation=55, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels(mat.index)
    ax.set_title("TN malignant support")
    ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.02).set_label("Cells")


def _plot_driver_match(ax, pred: pd.DataFrame) -> None:
    pred = pred.copy()
    pred["driver_matched_drug"] = pred["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])
    rows = []
    for driver, sub in pred.groupby("primary_driver_gene", observed=True):
        matched = sub[sub["driver_matched_drug"]]
        unmatched = sub[~sub["driver_matched_drug"]]
        if matched.empty:
            continue
        rows.append({"driver": driver, "matched": matched["response_score"].median(), "unmatched": unmatched["response_score"].median() if len(unmatched) else np.nan})
    df = pd.DataFrame(rows).sort_values("matched", ascending=True)
    y = np.arange(len(df))
    ax.barh(y - 0.17, df["matched"], height=0.32, color=OKABE_ITO["orange"], label="Matched")
    ax.barh(y + 0.17, df["unmatched"], height=0.32, color=OKABE_ITO["sky_blue"], label="Other")
    ax.set_yticks(y)
    ax.set_yticklabels(df["driver"])
    ax.set_xlabel("Median predicted delta L2")
    ax.set_title("Driver-matched drug ranking")
    ax.legend(frameon=False, loc="lower right", fontsize=6)


def _plot_programs(ax, pred: pd.DataFrame) -> None:
    program_cols = [c for c in pred.columns if c.startswith("program_")]
    sub = pred[pred["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])].copy()
    if sub.empty:
        sub = pred.copy()
    sub["driver_class"] = sub["primary_driver_gene"].astype(str) + " | " + sub["drug_target_class"].astype(str)
    groups = sub.groupby("driver_class", observed=True)[program_cols].median()
    groups = groups.loc[groups.abs().sum(axis=1).sort_values(ascending=False).head(8).index]
    mat = groups.T
    vmax = np.nanmax(np.abs(mat.values))
    im = ax.imshow(mat.values, aspect="auto", cmap="coolwarm", vmin=-vmax, vmax=vmax)
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels([_driver_class_label(x) for x in mat.columns], rotation=45, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels([c.replace("program_", "").replace("_", "/") for c in mat.index])
    ax.set_title("Predicted gene-program deltas")
    ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.02).set_label("Mean signed delta")


def _plot_validation(ax, eval_df: pd.DataFrame, pooled_ref: float) -> None:
    metrics = eval_df.groupby("validation_scope", observed=True)[["pearson_delta", "cosine_delta", "top100_up_overlap"]].median().reset_index()
    x = np.arange(len(metrics))
    width = 0.25
    ax.bar(x - width, metrics["pearson_delta"], width=width, color=OKABE_ITO["blue"], label="Pearson")
    ax.bar(x, metrics["cosine_delta"], width=width, color=OKABE_ITO["green"], label="Cosine")
    ax.bar(x + width, metrics["top100_up_overlap"], width=width, color=OKABE_ITO["reddish_purple"], label="Top100 up")
    ax.set_xticks(x)
    ax.set_xticklabels([_scope_label(v) for v in metrics["validation_scope"]])
    ax.set_title("Observed TX alignment (V2 pooled)")
    ax.legend(frameon=False, loc="best", fontsize=6)
    annotate_headline(ax, f"pooled ref = {pooled_ref:.4f}")


def build_figure(snap: dict | None = None):
    snap = compute_snapshot_metrics() if snap is None else snap
    support = load_v2_support()
    pred = load_v2_predictions()
    eval_df = load_v2_validation()
    set_cell_style()
    fig, axes = plt.subplots(2, 2, figsize=cell_figsize("full", height_mm=185), gridspec_kw={"height_ratios": [1.0, 1.1], "width_ratios": [1.05, 1.0]})
    ax = axes.ravel()
    _plot_support(ax[0], support)
    _plot_driver_match(ax[1], pred)
    _plot_programs(ax[2], pred)
    _plot_validation(ax[3], eval_df, snap["pooled_training_pearson_deltaX"])
    for axis, label in zip(ax, "ABCD"):
        panel_label(axis, label)
    fig.subplots_adjust(left=0.16, right=0.98, bottom=0.18, top=0.94, wspace=0.72, hspace=0.82)
    return fig, snap


def build_and_save(outdir: pathlib.Path = MAIN_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("pooled_training_pearson_deltaX", snap["pooled_training_pearson_deltaX"])
    fig, _ = build_figure(snap=snap)
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths


if __name__ == "__main__":
    for p in build_and_save():
        print(f"wrote {p}")
