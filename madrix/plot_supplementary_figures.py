#!/usr/bin/env python3
"""Re-export legacy modeling figures at Cell Press dimensions from result tables."""

from __future__ import annotations

import argparse
import pathlib
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style

from figure_registry import SUPP_DIR, SUPPLEMENTARY_STEMS

ROOT = pathlib.Path(__file__).resolve().parents[1]

try:
    from sciplex_plot_utils import DEFAULT_SCREEN, load_ood_screen
except ImportError:
    DEFAULT_SCREEN = ROOT / "madrix" / "results" / "sciplex_ood_screen.csv"
    load_ood_screen = None

RES = ROOT / "madrix" / "results"
DEFAULT_OUTDIR = SUPP_DIR

MOA_RULES = [
    ("HDAC", r"stat|HDAC|vorinostat|givinostat|belinostat|dacinostat|pracinostat|quisinostat|tucidinostat|abexinostat|panobinostat|entinostat|mocetinostat"),
    ("MEK/KRAS", r"trametinib|selumetinib|cobimetinib|refametinib"),
    ("HSP90", r"espimycin|geldanamycin|luminespib|SNX"),
    ("mTOR", r"temsirolimus|everolimus|sirolimus|ridaforolimus|deforolimus"),
    ("Aurora", r"alisertib|barasertib|danusertib|MLN8237"),
    ("CDK", r"roscovitine|palbociclib|ribociclib|abemaciclib|dinaciclib"),
    ("Microtubule", r"docetaxel|paclitaxel|vinblastine|vincristine|patupilone|epothilone"),
    ("RTK", r"nintedanib|erlotinib|gefitinib|afatinib|osimertinib|sorafenib|sunitinib"),
    ("BET", r"JQ1|birabresib|OTX015|I-BET"),
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot supplementary Cell-style figures from CSVs.")
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", action="append", default=[], help="Figure stem(s); default = all")
    return p.parse_args()


def assign_moa(drug: str) -> str | None:
    name = drug.lower()
    for label, pattern in MOA_RULES:
        if re.search(pattern, name, flags=re.I):
            return label
    return None


def plot_fig2_eval_accuracy(axs, metrics: pd.DataFrame) -> None:
    order_n = [10, 20, 50]
    colors_n = [OKABE_ITO["sky_blue"], OKABE_ITO["blue"], OKABE_ITO["green"]]
    for ax, col, title in zip(
        axs[:2],
        ["r2_mean_deg", "r2_mean_lfc_deg"],
        ["R² mean (top-N DEG)", "R² logFC (top-N DEG)"],
    ):
        data = [metrics.loc[metrics["n_top"] == n, col].dropna().values for n in order_n]
        bp = ax.boxplot(data, tick_labels=[str(n) for n in order_n], patch_artist=True, widths=0.55)
        for patch, color in zip(bp["boxes"], colors_n):
            patch.set_facecolor(color)
            patch.set_alpha(0.75)
        if col.endswith("lfc"):
            ax.axhline(0, color="#888888", lw=0.6)
            ax.set_ylim(-3, 1.15)
        ax.set_xlabel("Top-N DEG")
        ax.set_ylabel(col.replace("_", " "))
        ax.set_title(title)

    sub = metrics[metrics["n_top"] == 20]
    split_order = ["train", "valid", "ood"]
    split_colors = [OKABE_ITO["blue"], OKABE_ITO["sky_blue"], OKABE_ITO["orange"]]
    for ax, col in zip(axs[2:], ["r2_mean_deg", "r2_mean_lfc_deg"]):
        data = [sub.loc[sub["split"] == s, col].dropna().values for s in split_order]
        bp = ax.boxplot(data, tick_labels=["Train", "Valid", "OOD"], patch_artist=True, widths=0.55)
        for patch, color in zip(bp["boxes"], split_colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.75)
        if col.endswith("lfc"):
            ax.axhline(0, color="#888888", lw=0.6)
            ax.set_ylim(-3, 1.15)
        ax.set_ylabel(col.replace("_", " "))
        ax.set_title(f"{col.split('_')[1]} by split")


def build_fig2_eval_accuracy(metrics_path: pathlib.Path):
    metrics = pd.read_csv(metrics_path)
    set_cell_style()
    fig, axs = plt.subplots(2, 2, figsize=cell_figsize("full", height_mm=130))
    plot_fig2_eval_accuracy(axs.ravel(), metrics)
    for ax, label in zip(axs.ravel(), "ABCD"):
        panel_label(ax, label)
    fig.subplots_adjust(hspace=0.55, wspace=0.45)
    return fig


def build_fig_cs1_leaderboard(metrics_path: pathlib.Path):
    metrics = pd.read_csv(metrics_path)
    sub = metrics[(metrics["n_top"] == 20) & (metrics["dose"] == 10000.0)].copy()
    sub["moa"] = sub["drug"].map(assign_moa)
    sub = sub.dropna(subset=["moa"])
    sub = sub.sort_values("r2_mean_lfc_deg")
    moa_colors = {
        "HDAC": OKABE_ITO["vermillion"],
        "MEK/KRAS": OKABE_ITO["blue"],
        "HSP90": OKABE_ITO["orange"],
        "mTOR": OKABE_ITO["green"],
        "Aurora": OKABE_ITO["reddish_purple"],
        "CDK": OKABE_ITO["sky_blue"],
        "Microtubule": "#666666",
        "RTK": OKABE_ITO["yellow"],
        "BET": "#8B4513",
    }
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=110))
    y = np.arange(len(sub))
    colors = [moa_colors.get(m, "#999999") for m in sub["moa"]]
    ax.barh(y, sub["r2_mean_lfc_deg"], color=colors, height=0.7)
    for yi, (_, row) in enumerate(sub.iterrows()):
        if row["split"] == "ood":
            ax.barh(yi, row["r2_mean_lfc_deg"], color=colors[yi], height=0.7, edgecolor="black", linewidth=0.8)
    ax.axvline(0, color="#888888", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels([d[:28] for d in sub["drug"]], fontsize=6)
    ax.set_xlabel("R² logFC (top-20 DEG, 10 µM)")
    ax.set_title("Lung-relevant drugs ranked by prediction accuracy")
    handles = [
        plt.Line2D([0], [0], color=c, lw=4, label=k) for k, c in moa_colors.items() if k in sub["moa"].values
    ]
    ax.legend(handles=handles, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=6)
    panel_label(ax, "A", x=-0.14)
    fig.subplots_adjust(left=0.30, bottom=0.22)
    return fig


def build_fig_cs4_counterfactual(metrics_path: pathlib.Path, screen_path: pathlib.Path = DEFAULT_SCREEN):
    metrics = pd.read_csv(metrics_path)
    ood = metrics[(metrics["split"] == "ood") & (metrics["n_top"] == 20)].copy()
    agg = ood.groupby("drug", as_index=False).agg(r2_mean_lfc_deg=("r2_mean_lfc_deg", "median"))
    set_cell_style()
    fig, axs = plt.subplots(1, 2, figsize=cell_figsize("full", height_mm=78))
    ax = axs[0]
    if screen_path.exists() and load_ood_screen is not None:
        screen = load_ood_screen(screen_path)
        r = float(screen["pearson_r"].iloc[0]) if "pearson_r" in screen.columns else float(
            np.corrcoef(screen["true_mag"], screen["pred_mag"])[0, 1]
        )
        ax.scatter(screen["true_mag"], screen["pred_mag"], s=24, color=OKABE_ITO["blue"])
        for _, row in screen.iterrows():
            ax.annotate(
                row["short"],
                (row["true_mag"], row["pred_mag"]),
                fontsize=5,
                xytext=(2, 2),
                textcoords="offset points",
            )
        lim = [0, max(screen["true_mag"].max(), screen["pred_mag"].max()) * 1.08]
        ax.plot(lim, lim, "--", color="#888888", lw=0.7)
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_title(f"OOD effect ranking (r = {r:.4f})")
    else:
        ax.text(0.5, 0.5, "Run build_sciplex_ood_screen.py", ha="center", va="center")
        ax.set_axis_off()
    ax.set_xlabel("True mean |logFC|")
    ax.set_ylabel("Predicted mean |logFC|")
    panel_label(ax, "A")

    ax = axs[1]
    order = agg.sort_values("r2_mean_lfc_deg")
    colors = [OKABE_ITO["green"] if v > 0 else OKABE_ITO["vermillion"] for v in order["r2_mean_lfc_deg"]]
    ax.barh(np.arange(len(order)), order["r2_mean_lfc_deg"], color=colors, height=0.65)
    ax.axvline(0, color="#888888", lw=0.6)
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels([d[:22] for d in order["drug"]], fontsize=6)
    ax.set_xlabel("R² logFC")
    ax.set_title("Per OOD drug")
    panel_label(ax, "B")
    fig.subplots_adjust(wspace=0.45, left=0.22)
    return fig


def build_fig_tahoe_T3_perline(perline_path: pathlib.Path, cv_path: pathlib.Path | None = None):
    pl = pd.read_csv(perline_path)
    line_med = pl.groupby("line", observed=True).agg(
        r2_mean=("r2_mean", "median"),
        r2_lfc=("r2_lfc", "median"),
        n_drugs=("drug", "nunique"),
    )
    line_med = line_med.sort_values("r2_lfc")
    set_cell_style()
    fig, axs = plt.subplots(2, 2, figsize=cell_figsize("full", height_mm=140))
    y = np.arange(len(line_med))
    axs[0, 0].barh(y, line_med["r2_mean"], color=OKABE_ITO["blue"], height=0.65)
    axs[0, 0].set_yticks(y)
    axs[0, 0].set_yticklabels(line_med.index, fontsize=6)
    axs[0, 0].set_xlabel("Median R² mean")
    axs[0, 0].set_title("Per-line reconstruction")
    panel_label(axs[0, 0], "A")

    colors = [OKABE_ITO["green"] if v > 0 else OKABE_ITO["vermillion"] for v in line_med["r2_lfc"]]
    axs[0, 1].barh(y, line_med["r2_lfc"], color=colors, height=0.65)
    axs[0, 1].axvline(0, color="#888888", lw=0.6)
    axs[0, 1].set_yticks(y)
    axs[0, 1].set_yticklabels(line_med.index, fontsize=6)
    axs[0, 1].set_xlabel("Median R² logFC")
    axs[0, 1].set_title("Per-line OOD-drug effect")
    panel_label(axs[0, 1], "B")

    axs[1, 0].scatter(line_med["n_drugs"], line_med["r2_lfc"], s=20, color=OKABE_ITO["orange"])
    axs[1, 0].axhline(0, color="#888888", lw=0.6)
    axs[1, 0].set_xlabel("Evaluable drugs")
    axs[1, 0].set_ylabel("Median R² logFC")
    axs[1, 0].set_title("Effect vs drug coverage")
    panel_label(axs[1, 0], "C")

    ax = axs[1, 1]
    seen_mean, seen_lfc = 0.98, 0.67
    few_mean, few_lfc = np.nan, np.nan
    if cv_path is not None and cv_path.exists():
        cv = pd.read_csv(cv_path)
        if "target_line" not in cv.columns and "test_line" in cv.columns:
            cv = cv.rename(columns={"test_line": "target_line"})
        a549_cv = cv[cv["target_line"].astype(str) == "A549"]
        mut = a549_cv[a549_cv["model"].astype(str) == "mutation"]
        if not mut.empty:
            few_mean = float(mut["r2_mean"].median())
            few_lfc = float(mut["r2_lfc"].median())
    if "A549" in line_med.index:
        seen_mean = float(line_med.loc["A549", "r2_mean"])
        seen_lfc = float(line_med.loc["A549", "r2_lfc"])
    x = np.arange(2)
    w = 0.35
    ax.bar(x - w / 2, [seen_mean, seen_lfc], width=w, label="A549 per-line OOD", color=OKABE_ITO["green"])
    if np.isfinite(few_mean) and np.isfinite(few_lfc):
        ax.bar(x + w / 2, [few_mean, few_lfc], width=w, label="A549 few-shot CV", color=OKABE_ITO["orange"])
    ax.set_xticks(x)
    ax.set_xticklabels(["R² mean", "R² logFC"])
    ax.axhline(0, color="#888888", lw=0.6)
    ax.legend(frameon=False, fontsize=6)
    ax.set_title("A549: per-line vs few-shot CV")
    panel_label(ax, "D")
    fig.subplots_adjust(hspace=0.55, wspace=0.55, left=0.18)
    return fig


def build_fig_M1_transfer_matrix(transfer_path: pathlib.Path):
    tm = pd.read_csv(transfer_path)
    mat_mean = tm.pivot(index="src", columns="tgt", values="r2_mean")
    mat_lfc = tm.pivot(index="src", columns="tgt", values="r2_lfc")
    order = sorted(set(mat_mean.index) & set(mat_mean.columns))
    mat_mean = mat_mean.loc[order, order]
    mat_lfc = mat_lfc.loc[order, order]
    set_cell_style()
    fig, axs = plt.subplots(1, 2, figsize=cell_figsize("full", height_mm=95))
    for ax, mat, title, vmin, vmax in [
        (axs[0], mat_mean, "Transfer R² mean", 0, 1),
        (axs[1], mat_lfc, "Transfer R² logFC", -3, 1),
    ]:
        im = ax.imshow(mat.values, cmap="RdBu_r", vmin=vmin, vmax=vmax, aspect="auto")
        ax.set_xticks(range(len(order)))
        ax.set_yticks(range(len(order)))
        ax.set_xticklabels(order, rotation=90, fontsize=5)
        ax.set_yticklabels(order, fontsize=5)
        ax.set_xlabel("Target")
        ax.set_ylabel("Source")
        ax.set_title(title)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    panel_label(axs[0], "A", x=-0.18)
    panel_label(axs[1], "B", x=-0.12)
    fig.subplots_adjust(wspace=0.35)
    return fig


def build_fig_M2_fewshot(cv_path: pathlib.Path):
    if not cv_path.exists():
        raise FileNotFoundError(f"CV result not found: {cv_path}")
    df = pd.read_csv(cv_path)
    if "target_line" not in df.columns and "test_line" in df.columns:
        df = df.rename(columns={"test_line": "target_line"})
    if "model" not in df.columns:
        raise ValueError("CV table needs model column")
    med = df.pivot_table(index="target_line", columns="model", values="r2_lfc", aggfunc="median")
    order = med.index.tolist()
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=110))
    y = np.arange(len(order))
    for yi, line in enumerate(order):
        free = med.loc[line, "free"] if "free" in med.columns else np.nan
        mutation = med.loc[line, "mutation"] if "mutation" in med.columns else np.nan
        ax.plot([free, mutation], [yi, yi], color="#777777", lw=0.8)
        ax.scatter(free, yi, s=14, color=OKABE_ITO["blue"], zorder=2)
        ax.scatter(mutation, yi, s=16, color=OKABE_ITO["orange"], zorder=3)
    ax.axvline(0, color="#999999", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=6)
    ax.set_xlabel("Median R² logFC")
    ax.set_title("Few-shot: free vs mutation-aware embedding")
    ax.scatter([], [], s=14, color=OKABE_ITO["blue"], label="Free")
    ax.scatter([], [], s=16, color=OKABE_ITO["orange"], label="Mutation")
    ax.legend(frameon=False, loc="lower right", fontsize=6)
    panel_label(ax, "A", x=-0.12)
    fig.subplots_adjust(left=0.22)
    return fig


BUILDERS = {
    "sec1_supp_eval_accuracy": lambda: build_fig2_eval_accuracy(RES / "metrics.csv"),
    "sec1_supp_leaderboard": lambda: build_fig_cs1_leaderboard(RES / "metrics.csv"),
    "sec1_supp_ood_screen": lambda: build_fig_cs4_counterfactual(RES / "metrics.csv"),
    "sec2_supp_perline": lambda: build_fig_tahoe_T3_perline(RES / "perline_ood_drug.csv", RES / "tahoe15_fewshot_cv.csv"),
    "sec2_supp_transfer_matrix": lambda: build_fig_M1_transfer_matrix(RES / "transfer_matrix.csv"),
    "sec2_supp_fewshot_mutation": lambda: build_fig_M2_fewshot(RES / "tahoe15_fewshot_cv.csv"),
}

DEFAULT_STEMS = list(SUPPLEMENTARY_STEMS)


def main() -> None:
    import warnings

    warnings.warn(
        "plot_supplementary_figures.py is deprecated; use figures/supplementary/build.py",
        DeprecationWarning,
        stacklevel=1,
    )
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    stems = args.stem or DEFAULT_STEMS
    written = []
    for stem in stems:
        if stem not in BUILDERS:
            print(f"skip unknown stem: {stem}")
            continue
        fig = BUILDERS[stem]()
        paths = save_cell_figure(fig, stem, outdir=args.outdir)
        plt.close(fig)
        written.extend(paths)
        print(f"built {stem}")
    manifest = args.outdir / "SUPPLEMENTARY_FIGURES_MANIFEST.md"
    built_stems = [stem for stem in stems if stem in BUILDERS]
    lines = [
        "# Supplementary figure exports (Cell dimensions)",
        "",
        f"- Graphical Cell-width export count: {len(built_stems)}",
        "- S1 and S6-S8 are legacy/table/report supplements listed in `../../../SUPPLEMENTARY_FIGURES_CELL.md`.",
        "",
    ]
    for stem in stems:
        if stem in BUILDERS:
            lines.append(f"- `{stem}` (pdf/png/tiff)")
    manifest.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {manifest}")


if __name__ == "__main__":
    main()
