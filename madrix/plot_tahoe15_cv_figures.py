#!/usr/bin/env python3
"""Build Cell-style Tahoe-15 CV result figures."""

from __future__ import annotations

import argparse
import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import (
    OKABE_ITO,
    cell_figsize,
    panel_label,
    save_cell_figure,
    set_cell_style,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_CV = ROOT / "madrix" / "results" / "tahoe15_fewshot_cv.csv"
DEFAULT_PERLINE = ROOT / "madrix" / "results" / "perline_ood_drug.csv"
from figure_registry import MAIN_DIR as DEFAULT_OUTDIR


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot Tahoe-15 CV Cell-style figure draft.")
    p.add_argument("--cv", type=pathlib.Path, default=DEFAULT_CV)
    p.add_argument("--perline", type=pathlib.Path, default=DEFAULT_PERLINE)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="sec2_tahoe_genotype")
    return p.parse_args()


def cv_is_paired(df: pd.DataFrame) -> bool:
    if "model" not in df.columns:
        return False
    models = set(df["model"].astype(str).unique())
    return {"free", "mutation"}.issubset(models) and df["target_line"].nunique() >= 2


def load_cv(path: pathlib.Path):
    if not path.exists():
        raise FileNotFoundError(f"No CV result found at {path}")
    df = pd.read_csv(path)
    if "target_line" not in df.columns and "test_line" in df.columns:
        df = df.rename(columns={"test_line": "target_line"})
    if not cv_is_paired(df):
        raise ValueError(
            "CV results need both free and mutation model arms across multiple targets. "
            f"Checked: {path}"
        )
    return df, path


def paired_cv(df: pd.DataFrame) -> pd.DataFrame:
    pivot = df.pivot_table(
        index=["target_line", "drug"],
        columns="model",
        values="r2_lfc",
        aggfunc="median",
    )
    if not {"free", "mutation"}.issubset(pivot.columns):
        raise ValueError("CV results need both free and mutation model arms")
    paired = pivot.dropna(subset=["free", "mutation"]).copy()
    paired["delta"] = paired["mutation"] - paired["free"]
    return paired.reset_index()


def target_order(paired: pd.DataFrame) -> list[str]:
    med = paired.groupby("target_line", observed=True)["delta"].median().sort_values()
    return med.index.tolist()


def plot_perline_medians(ax, perline_path: pathlib.Path) -> None:
    if not perline_path.exists():
        ax.text(0.5, 0.5, "perline_ood_drug.csv missing", ha="center", va="center")
        ax.set_axis_off()
        return
    perline = pd.read_csv(perline_path)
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
    if "A549" in med.index:
        yi = list(med.index).index("A549")
        ax.scatter(med.loc["A549"], yi, s=36, facecolors="none", edgecolors="black", linewidths=0.8, zorder=4)


def plot_transfer(ax, transfer_path: pathlib.Path) -> None:
    if not transfer_path.exists():
        ax.text(0.5, 0.5, "transfer_matrix.csv missing", ha="center", va="center")
        ax.set_axis_off()
        return
    tm = pd.read_csv(transfer_path)
    mat = tm.pivot(index="src", columns="tgt", values="r2_lfc")
    order = sorted(set(mat.index) & set(mat.columns))
    mat = mat.loc[order, order]
    vmax = max(1.0, np.nanpercentile(np.abs(mat.values), 95))
    im = ax.imshow(mat.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(order)))
    ax.set_yticks(range(len(order)))
    ax.set_xticklabels(order, rotation=90)
    ax.set_yticklabels(order)
    ax.set_xlabel("Target line")
    ax.set_ylabel("Source line")
    ax.set_title("Single-source transfer")
    for i in range(len(order)):
        ax.scatter(i, i, s=7, c="black", marker="s")
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.025)
    cb.ax.set_title("R2 logFC", fontsize=6, pad=3)


def plot_line_medians(ax, df: pd.DataFrame, order: list[str]) -> None:
    med = df.pivot_table(index="target_line", columns="model", values="r2_lfc", aggfunc="median")
    y = np.arange(len(order))
    for yi, line in zip(y, order):
        free = med.loc[line, "free"]
        mutation = med.loc[line, "mutation"]
        ax.plot([free, mutation], [yi, yi], color="#777777", lw=0.8, zorder=1)
        ax.scatter(free, yi, s=14, color=OKABE_ITO["blue"], label="Free" if yi == 0 else None, zorder=2)
        ax.scatter(
            mutation,
            yi,
            s=16,
            color=OKABE_ITO["orange"],
            label="Mutation" if yi == 0 else None,
            zorder=3,
        )
    ax.axvline(0, color="#999999", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(order)
    ax.set_ylim(-0.65, len(order) + 0.65)
    ax.set_xlabel("Median R2 logFC")
    ax.set_ylabel("")
    ax.set_title("Few-shot target-line performance")
    ax.legend(
        frameon=False,
        loc="upper right",
        bbox_to_anchor=(1.0, 1.0),
        ncol=2,
        borderaxespad=0,
        handletextpad=0.35,
        columnspacing=0.9,
    )


def plot_condition_deltas(ax, paired: pd.DataFrame, order: list[str]) -> None:
    rng = np.random.default_rng(0)
    for yi, line in enumerate(order):
        vals = paired.loc[paired["target_line"] == line, "delta"].to_numpy()
        jitter = rng.uniform(-0.18, 0.18, size=len(vals))
        ax.scatter(vals, yi + jitter, s=8, color="#999999", alpha=0.5, linewidth=0)
        ax.scatter(np.median(vals), yi, s=24, color=OKABE_ITO["orange"], zorder=3)
    ax.axvline(0, color="black", lw=0.7)
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels(order)
    ax.set_xlabel("Delta R2 logFC, mutation - free")
    ax.set_title("Condition-level mutation benefit")


def plot_win_fraction(ax, paired: pd.DataFrame, df: pd.DataFrame) -> None:
    if "true_lfc_mean_abs" in df.columns:
        effect = df.pivot_table(
            index=["target_line", "drug"],
            values="true_lfc_mean_abs",
            aggfunc="median",
        )
        merged = paired.join(effect, on=["target_line", "drug"])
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
    else:
        win = paired.assign(win=paired["delta"] > 0).groupby("target_line", observed=True)["win"].mean()
        win = win.sort_values()
        x = np.arange(len(win))
        ax.bar(x, win.values, color=OKABE_ITO["green"], width=0.65)
        ax.set_xticks(x)
        ax.set_xticklabels(win.index, rotation=90)
        ax.set_xlabel("Target line")
    ax.axhline(0.5, color="#777777", lw=0.7, ls="--")
    ax.set_ylim(0, 1)
    ax.set_ylabel("Mutation win fraction")
    ax.set_title("Paired condition wins")


def build_figure(cv: pd.DataFrame, perline_path: pathlib.Path):
    set_cell_style()
    paired = paired_cv(cv)
    order = target_order(paired)
    fig = plt.figure(figsize=cell_figsize("full", height_mm=172))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.0], height_ratios=[1.0, 1.0])

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    plot_perline_medians(ax_a, perline_path)
    plot_line_medians(ax_b, cv, order)
    plot_condition_deltas(ax_c, paired, order)
    plot_win_fraction(ax_d, paired, cv)

    for ax, label in zip([ax_a, ax_b, ax_c, ax_d], "ABCD"):
        panel_label(ax, label)
    fig.subplots_adjust(wspace=0.48, hspace=0.5)
    return fig


def main() -> None:
    import warnings

    warnings.warn(
        "plot_tahoe15_cv_figures.py is deprecated; use figures/sec2_tahoe_genotype.py",
        DeprecationWarning,
        stacklevel=1,
    )
    args = parse_args()
    cv, source = load_cv(args.cv)
    fig = build_figure(cv, args.perline)
    paths = save_cell_figure(fig, args.stem, outdir=args.outdir)
    print(f"CV source: {source}")
    for path in paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
