#!/usr/bin/env python3
"""Figure 1 — data axes, architecture, evaluation map."""

from __future__ import annotations

import csv
import json
import pathlib

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import MAIN_DIR

ROOT = pathlib.Path(__file__).resolve().parents[2]
STEM = "sec0_architecture"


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


def _draw_box(ax, xy, w, h, text, facecolor, edgecolor="#333333", fontsize=6.5):
    box = FancyBboxPatch(
        xy, w, h,
        boxstyle="round,pad=0.02,rounding_size=0.02",
        linewidth=0.8, edgecolor=edgecolor, facecolor=facecolor,
    )
    ax.add_patch(box)
    ax.text(xy[0] + w / 2, xy[1] + h / 2, text, ha="center", va="center", fontsize=fontsize, wrap=True)


def _arrow(ax, start, end, color="#555555"):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=8, linewidth=0.7, color=color, shrinkA=2, shrinkB=2))


def build_figure(nums: dict | None = None):
    nums = nums or load_qc_numbers()
    set_cell_style()
    fig, axes = plt.subplots(1, 3, figsize=cell_figsize("full", height_mm=72))

    ax = axes[0]
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.set_title("Training data axes", fontsize=7, pad=4)
    _draw_box(ax, (0.05, 0.58), 0.9, 0.32, f"sci-Plex 3 A549\n{nums['sciplex_cells']:,} cells · {nums['sciplex_genes']} genes\n§1 Chemistry / OOD-drug", OKABE_ITO["sky_blue"])
    _draw_box(ax, (0.05, 0.12), 0.9, 0.38, f"Tahoe lung lines\n{nums['tahoe_lines']} lines · {nums['tahoe_cells']} cells\n§2 Genotype / few-shot CV", OKABE_ITO["green"])
    _draw_box(ax, (0.05, 0.02), 0.9, 0.08, f"Maynard tumor scRNA-seq · {nums['maynard_cells']:,} cells · {nums['maynard_tn']} TN malignant controls", OKABE_ITO["reddish_purple"], fontsize=6)

    ax = axes[1]
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.set_title("Mutation-aware chemCPA", fontsize=7, pad=4)
    _draw_box(ax, (0.04, 0.70), 0.27, 0.22, "Basal counts\nencoder → z_basal", OKABE_ITO["sky_blue"])
    _draw_box(ax, (0.365, 0.70), 0.27, 0.22, "MoLFormer\nSMILES + dose", OKABE_ITO["orange"])
    _draw_box(ax, (0.69, 0.70), 0.27, 0.22, "MutationEmbedding\ncontext / genotype", OKABE_ITO["green"])
    _draw_box(ax, (0.18, 0.36), 0.64, 0.16, "Latent composition +\nadversarial disentanglement", "#EEEEEE", fontsize=6)
    _draw_box(ax, (0.24, 0.06), 0.52, 0.22, "NB decoder → predicted counts\nΔX = log1p(pred) − log1p(basal)", OKABE_ITO["blue"], edgecolor=OKABE_ITO["blue"])
    _arrow(ax, (0.17, 0.70), (0.34, 0.52))
    _arrow(ax, (0.50, 0.70), (0.50, 0.52))
    _arrow(ax, (0.83, 0.70), (0.66, 0.52))
    _arrow(ax, (0.50, 0.36), (0.50, 0.28))

    ax = axes[2]
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.set_title("Evaluation regimes", fontsize=7, pad=4)
    for x, y, label, sec in [
        (0.05, 0.62, "OOD drug\n(sci-Plex)", "§1"),
        (0.05, 0.34, "Per-line OOD +\nfew-shot CV", "§2"),
        (0.05, 0.06, "Patient LOPO +\nstate validation", "§3a–c"),
    ]:
        fc = [OKABE_ITO["sky_blue"], OKABE_ITO["green"], OKABE_ITO["reddish_purple"]][0 if y > 0.5 else (1 if y > 0.2 else 2)]
        _draw_box(ax, (x, y), 0.55, 0.22, label, fc)
        ax.text(0.72, y + 0.11, sec, fontsize=7, fontweight="bold", va="center")
        _arrow(ax, (0.60, y + 0.11), (0.70, y + 0.11))

    for ax, label in zip(axes, "ABC"):
        panel_label(ax, label, x=-0.10, y=1.06)
    fig.subplots_adjust(wspace=0.42, left=0.04, right=0.98)
    return fig


def build_and_save(outdir: pathlib.Path = MAIN_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    fig = build_figure()
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths


if __name__ == "__main__":
    import matplotlib.pyplot as plt
    for p in build_and_save():
        print(f"wrote {p}")
