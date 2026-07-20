#!/usr/bin/env python3
"""Cell-style Figure 1: data axes, chemCPA architecture, evaluation splits."""

from __future__ import annotations

import argparse
import csv
import json
import pathlib

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style

ROOT = pathlib.Path(__file__).resolve().parents[1]
from figure_registry import MAIN_DIR as DEFAULT_OUTDIR


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot Figure 1 architecture schematic.")
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="sec0_architecture")
    return p.parse_args()


def load_qc_numbers() -> dict:
    maynard = ROOT / "madrix" / "results" / "tissue_maynard_v2" / "maynard_v2_annotation_qc.json"
    exploration_summary = ROOT / "datasets" / "exploration" / "dataset_summary.csv"
    out = {
        "maynard_cells": 19777,
        "maynard_patients": 7,
        "maynard_tn": 633,
        "tahoe_lines": 15,
        "tahoe_cells": "40,707",
        "sciplex_cells": 243373,
        "sciplex_genes": 5000,
    }
    if maynard.exists():
        m = json.loads(maynard.read_text(encoding="utf-8"))
        out["maynard_cells"] = m.get("n_cells", out["maynard_cells"])
        out["maynard_tn"] = m.get("tissue_role_v2_counts", {}).get("train_control", out["maynard_tn"])
    if exploration_summary.exists():
        with exploration_summary.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                if row.get("dataset") == "sci-Plex 3 (A549)":
                    out["sciplex_cells"] = int(row.get("cells") or out["sciplex_cells"])
                    out["sciplex_genes"] = int(row.get("genes") or out["sciplex_genes"])
                elif row.get("dataset") == "Tahoe-100M (lung)":
                    cells = int(row.get("cells") or 0)
                    out["tahoe_cells"] = f"{cells:,}" if cells else out["tahoe_cells"]
                    out["tahoe_lines"] = int(row.get("cell_lines") or out["tahoe_lines"])
    return out


def draw_box(ax, xy, w, h, text, facecolor, edgecolor="#333333", fontsize=6.5):
    box = FancyBboxPatch(
        xy,
        w,
        h,
        boxstyle="round,pad=0.02,rounding_size=0.02",
        linewidth=0.8,
        edgecolor=edgecolor,
        facecolor=facecolor,
    )
    ax.add_patch(box)
    ax.text(xy[0] + w / 2, xy[1] + h / 2, text, ha="center", va="center", fontsize=fontsize, wrap=True)


def arrow(ax, start, end, color="#555555"):
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=8,
            linewidth=0.7,
            color=color,
            shrinkA=2,
            shrinkB=2,
        )
    )


def panel_data(ax, nums: dict) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Training data axes", fontsize=7, pad=4)
    blocks = [
        (0.05, 0.58, 0.9, 0.32, f"sci-Plex 3 A549\n{nums['sciplex_cells']:,} cells · {nums['sciplex_genes']} genes\nChemical / OOD-drug axis", OKABE_ITO["sky_blue"]),
        (0.05, 0.12, 0.9, 0.38, f"Tahoe lung lines\n{nums['tahoe_lines']} lines · {nums['tahoe_cells']} cells\nMutation / cross-line axis", OKABE_ITO["green"]),
    ]
    for x, y, w, h, txt, fc in blocks:
        draw_box(ax, (x, y), w, h, txt, fc)
    draw_box(
        ax,
        (0.05, 0.02),
        0.9,
        0.08,
        f"Maynard 2020 tumor scRNA-seq · {nums['maynard_cells']:,} cells · {nums['maynard_tn']} TN malignant controls",
        OKABE_ITO["reddish_purple"],
        fontsize=6,
    )


def panel_model(ax) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Mutation-aware chemCPA", fontsize=7, pad=4)
    draw_box(ax, (0.04, 0.70), 0.27, 0.22, "Basal counts\nencoder → z_basal", OKABE_ITO["sky_blue"])
    draw_box(ax, (0.365, 0.70), 0.27, 0.22, "MoLFormer\nSMILES + dose", OKABE_ITO["orange"])
    draw_box(ax, (0.69, 0.70), 0.27, 0.22, "MutationEmbedding\ncontext / genotype", OKABE_ITO["green"])
    draw_box(ax, (0.18, 0.36), 0.64, 0.16, "Latent composition +\nadversarial disentanglement", "#EEEEEE", fontsize=6)
    draw_box(ax, (0.24, 0.06), 0.52, 0.22, "NB decoder → predicted counts\nΔX = log1p(pred) − log1p(basal)", OKABE_ITO["blue"], edgecolor=OKABE_ITO["blue"])
    arrow(ax, (0.17, 0.70), (0.34, 0.52))
    arrow(ax, (0.50, 0.70), (0.50, 0.52))
    arrow(ax, (0.83, 0.70), (0.66, 0.52))
    arrow(ax, (0.50, 0.36), (0.50, 0.28))


def panel_eval(ax) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Evaluation regimes → Figures", fontsize=7, pad=4)
    items = [
        (0.05, 0.62, "OOD drug\n(sci-Plex)", "Fig 2", OKABE_ITO["sky_blue"]),
        (0.05, 0.34, "Per-line OOD +\nfew-shot CV", "Fig 3", OKABE_ITO["green"]),
        (0.05, 0.06, "Patient LOPO +\nstate validation", "§3a–c", OKABE_ITO["reddish_purple"]),
    ]
    for x, y, label, fig, fc in items:
        draw_box(ax, (x, y), 0.55, 0.22, label, fc)
        ax.text(0.72, y + 0.11, fig, fontsize=7, fontweight="bold", va="center")
        arrow(ax, (0.60, y + 0.11), (0.70, y + 0.11))


def build_figure(nums: dict):
    set_cell_style()
    fig, axes = plt.subplots(1, 3, figsize=cell_figsize("full", height_mm=72))
    panel_data(axes[0], nums)
    panel_model(axes[1])
    panel_eval(axes[2])
    for ax, label in zip(axes, "ABC"):
        panel_label(ax, label, x=-0.10, y=1.06)
    fig.subplots_adjust(wspace=0.42, left=0.04, right=0.98)
    return fig


def main() -> None:
    import warnings

    warnings.warn(
        "plot_fig1_architecture.py is deprecated; use figures/sec0_architecture.py",
        DeprecationWarning,
        stacklevel=1,
    )
    args = parse_args()
    nums = load_qc_numbers()
    fig = build_figure(nums)
    paths = save_cell_figure(fig, args.stem, outdir=args.outdir)
    plt.close(fig)
    for path in paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
