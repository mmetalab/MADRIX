#!/usr/bin/env python3
"""Figure 3 — Tahoe per-line OOD and few-shot genotype conditioning."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import MAIN_DIR
from figures.data_loaders import (
    compute_snapshot_metrics,
    load_perline,
    load_tahoe_cv,
    paired_tahoe_cv_drug_only,
)
from figures.metrics_contract import assert_approx, assert_int
from figures.panels.common import annotate_headline

STEM = "sec2_tahoe_genotype"
HIGHLIGHT_LINES = {"A549", "SHP-77"}


def _target_order(paired: pd.DataFrame) -> list[str]:
    med = paired.groupby("target_line", observed=True)["delta"].median().sort_values()
    return med.index.tolist()


def _plot_perline(ax, perline: pd.DataFrame, snap: dict) -> None:
    med = perline.groupby("line", observed=True)["r2_lfc"].median().sort_values()
    n_pos = int((med > 0).sum())
    y = np.arange(len(med))
    colors = [OKABE_ITO["green"] if v > 0 else OKABE_ITO["vermillion"] for v in med.values]
    ax.barh(y, med.values, color=colors, height=0.72)
    ax.axvline(0, color="#888888", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(med.index)
    ax.set_xlabel("Median R² logFC (held-out drugs)")
    ax.set_title(f"Per-line OOD models ({n_pos}/{len(med)} positive)")
    annotate_headline(ax, f"{n_pos}/{len(med)} positive · A549 = {snap['a549_perline_median']:.3f}")
    for line in HIGHLIGHT_LINES:
        if line in med.index:
            yi = list(med.index).index(line)
            ax.scatter(med.loc[line], yi, s=40, facecolors="none", edgecolors="black", linewidths=1.0, zorder=4)


def _plot_line_medians(ax, cv: pd.DataFrame, order: list[str]) -> None:
    med = cv.pivot_table(index="target_line", columns="model", values="r2_lfc", aggfunc="median")
    y = np.arange(len(order))
    for yi, line in enumerate(order):
        free = med.loc[line, "free"]
        mutation = med.loc[line, "mutation"]
        lw = 1.2 if line in HIGHLIGHT_LINES else 0.8
        ax.plot([free, mutation], [yi, yi], color="#777777", lw=lw, zorder=1)
        ax.scatter(free, yi, s=14, color=OKABE_ITO["blue"], label="Free" if yi == 0 else None, zorder=2)
        ax.scatter(mutation, yi, s=16, color=OKABE_ITO["orange"], label="Mutation" if yi == 0 else None, zorder=3)
    ax.axvline(0, color="#999999", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(order)
    ax.set_ylim(-0.65, len(order) + 0.65)
    ax.set_xlabel("Median R² logFC")
    ax.set_title("Few-shot target-line performance")
    ax.legend(frameon=False, loc="upper right", fontsize=6, ncol=2)


def _plot_condition_deltas(ax, paired: pd.DataFrame, order: list[str], median_delta: float) -> None:
    rng = np.random.default_rng(0)
    for yi, line in enumerate(order):
        vals = paired.loc[paired["target_line"] == line, "delta"].to_numpy()
        jitter = rng.uniform(-0.18, 0.18, size=len(vals))
        ax.scatter(vals, yi + jitter, s=8, color="#999999", alpha=0.5, linewidth=0)
        ax.scatter(np.median(vals), yi, s=24, color=OKABE_ITO["orange"], zorder=3)
    ax.axvline(0, color="black", lw=0.7)
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels(order)
    ax.set_xlabel("Δ R² logFC (mutation − free)")
    ax.set_title("Condition-level mutation benefit")
    annotate_headline(ax, f"median Δ = {median_delta:+.4f}")


def _plot_win_fraction(ax, paired: pd.DataFrame, cv: pd.DataFrame, win_pct: float) -> None:
    if "true_lfc_mean_abs" not in cv.columns:
        raise ValueError("tahoe15_fewshot_cv.csv missing true_lfc_mean_abs for effect-size stratification")
    effect = cv.pivot_table(index=["target_line", "drug"], values="true_lfc_mean_abs", aggfunc="median")
    merged = paired.set_index(["target_line", "drug"]).join(effect).reset_index()
    merged = merged.dropna(subset=["true_lfc_mean_abs"]).copy()
    merged["effect_bin"] = pd.qcut(
        merged["true_lfc_mean_abs"],
        q=min(3, merged["true_lfc_mean_abs"].nunique()),
        labels=False,
        duplicates="drop",
    )
    labels = ["Low", "Mid", "High"][: int(merged["effect_bin"].nunique())]
    merged["win"] = merged["delta"] > 0
    win = merged.groupby("effect_bin", observed=True)["win"].mean()
    x = np.arange(len(win))
    ax.bar(x, win.values, color=OKABE_ITO["green"], width=0.65)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_xlabel("True effect-size bin")
    ax.axhline(0.5, color="#777777", lw=0.7, ls="--")
    ax.set_ylim(0, 1)
    ax.set_ylabel("Mutation win fraction")
    ax.set_title("Paired condition wins")
    annotate_headline(ax, f"overall win = {win_pct:.1f}%")


def build_figure(snap: dict | None = None):
    snap = compute_snapshot_metrics() if snap is None else snap
    cv = load_tahoe_cv()
    perline = load_perline()
    paired = paired_tahoe_cv_drug_only(cv)
    order = _target_order(paired)
    set_cell_style()
    fig = plt.figure(figsize=cell_figsize("full", height_mm=172))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.0], height_ratios=[1.0, 1.0])
    ax_a, ax_b, ax_c, ax_d = (fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2))
    _plot_perline(ax_a, perline, snap)
    _plot_line_medians(ax_b, cv, order)
    _plot_condition_deltas(ax_c, paired, order, snap["tahoe_median_delta_r2_logfc"])
    _plot_win_fraction(ax_d, paired, cv, snap["tahoe_mutation_win_percent"])
    for ax, label in zip([ax_a, ax_b, ax_c, ax_d], "ABCD"):
        panel_label(ax, label)
    fig.subplots_adjust(wspace=0.48, hspace=0.5)
    return fig, snap


def build_and_save(outdir: pathlib.Path = MAIN_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_int("tahoe_paired_comparisons", int(snap["tahoe_paired_comparisons"]))
        assert_approx("tahoe_mutation_win_percent", snap["tahoe_mutation_win_percent"])
        assert_approx("tahoe_median_delta_r2_logfc", snap["tahoe_median_delta_r2_logfc"])
        assert_int("perline_positive_lines", int(snap["perline_positive_lines"]), expected=10)
        assert_int("perline_evaluable_lines", int(snap["perline_evaluable_lines"]), expected=14)
        assert_approx("a549_perline_median", snap["a549_perline_median"], expected=0.674, tol=0.01)
    fig, _ = build_figure(snap=snap)
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths


if __name__ == "__main__":
    for p in build_and_save():
        print(f"wrote {p}")
