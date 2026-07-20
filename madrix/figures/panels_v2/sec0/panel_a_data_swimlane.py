#!/usr/bin/env python3
"""Panel A — three-act data swimlane."""

from __future__ import annotations

import csv
import json
import pathlib

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.panels_v2.export_panel import save_panel

ROOT = pathlib.Path(__file__).resolve().parents[4]
STEM = "sec0_architecture"
LETTER = "A"
SLUG = "data_swimlane"


def _load_nums() -> dict:
    out = {"sciplex_cells": 243373, "sciplex_drugs": 188, "tahoe_cells": 40707, "tahoe_lines": 15,
           "maynard_cells": 19777, "maynard_patients": 7, "maynard_tn": 633}
    qc = ROOT / "madrix" / "results" / "tissue_maynard_v2" / "maynard_v2_annotation_qc.json"
    if qc.exists():
        m = json.loads(qc.read_text(encoding="utf-8"))
        out["maynard_cells"] = m.get("n_cells", out["maynard_cells"])
        out["maynard_tn"] = m.get("tissue_role_v2_counts", {}).get("train_control", out["maynard_tn"])
    summary = ROOT / "datasets" / "exploration" / "dataset_summary.csv"
    if summary.exists():
        with summary.open(newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                if row.get("dataset") == "sci-Plex 3 (A549)":
                    out["sciplex_cells"] = int(row.get("cells") or out["sciplex_cells"])
                    out["sciplex_drugs"] = int(row.get("drugs") or out["sciplex_drugs"])
                elif row.get("dataset") == "Tahoe-100M (lung)":
                    out["tahoe_cells"] = int(row.get("cells") or out["tahoe_cells"])
                    out["tahoe_lines"] = int(row.get("cell_lines") or out["tahoe_lines"])
    return out


def build(assert_metrics: bool = True):
    n = _load_nums()
    lanes = [
        ("Act 1 — Chemistry", "sci-Plex 3 A549", f"{n['sciplex_cells']:,} cells · {n['sciplex_drugs']} drugs", OKABE_ITO["sky_blue"]),
        ("Act 2 — Genotype", "Tahoe lung", f"{n['tahoe_cells']:,} cells · {n['tahoe_lines']} lines", OKABE_ITO["green"]),
        ("Act 3 — Patients", "Maynard tumor scRNA-seq", f"{n['maynard_cells']:,} cells · {n['maynard_patients']} patients · {n['maynard_tn']} TN malignant", OKABE_ITO["reddish_purple"]),
    ]
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=52))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    for i, (act, ds, badge, color) in enumerate(lanes):
        y = 0.72 - i * 0.28
        ax.add_patch(FancyBboxPatch((0.02, y - 0.08), 0.18, 0.16, boxstyle="round,pad=0.02", facecolor=color, edgecolor="#333", lw=0.8))
        ax.text(0.11, y, act, ha="center", va="center", fontsize=6.5, fontweight="bold")
        ax.add_patch(FancyBboxPatch((0.24, y - 0.08), 0.74, 0.16, boxstyle="round,pad=0.02", facecolor="#F7F7F7", edgecolor="#333", lw=0.8))
        ax.text(0.28, y + 0.02, ds, ha="left", va="center", fontsize=7, fontweight="bold")
        ax.text(0.28, y - 0.04, badge, ha="left", va="center", fontsize=6)
        if i < len(lanes) - 1:
            ax.annotate("", xy=(0.11, y - 0.1), xytext=(0.11, y - 0.18), arrowprops=dict(arrowstyle="->", lw=0.8, color="#555"))
    ax.set_title("Three training data axes", fontsize=7, pad=4)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.88, bottom=0.08)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
