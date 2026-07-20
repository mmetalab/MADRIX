#!/usr/bin/env python3
"""Panel C — evaluation decision tree."""

from __future__ import annotations

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.panels_v2.export_panel import save_panel

STEM = "sec0_architecture"
LETTER = "C"
SLUG = "eval_flowchart"


def build(assert_metrics: bool = True):
    nodes = [
        (0.5, 0.88, "Train mutation-aware chemCPA", "#EEEEEE", 0.72, 0.08),
        (0.5, 0.72, "Unseen drug (sci-Plex OOD)", OKABE_ITO["sky_blue"], 0.72, 0.1),
        (0.5, 0.54, "Per-line OOD + few-shot CV", OKABE_ITO["green"], 0.72, 0.1),
        (0.5, 0.36, "Patient LOPO tissue validation", OKABE_ITO["reddish_purple"], 0.72, 0.1),
        (0.5, 0.18, "Driver × state biology", OKABE_ITO["orange"], 0.72, 0.1),
    ]
    leaves = ["sec1", "sec2", "sec3b", "sec3c"]
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=95))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    for (cx, cy, text, fc, w, h), leaf in zip(nodes[1:], leaves):
        ax.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h, boxstyle="round,pad=0.02", facecolor=fc, edgecolor="#333", lw=0.7))
        ax.text(cx, cy, text, ha="center", va="center", fontsize=6)
        ax.text(0.88, cy, leaf, ha="left", va="center", fontsize=6, fontweight="bold")
        ax.annotate("", xy=(cx, cy - h / 2 - 0.01), xytext=(cx, cy - h / 2 - 0.06), arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#555"))
    cx, cy, text, fc, w, h = nodes[0]
    ax.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h, boxstyle="round,pad=0.02", facecolor=fc, edgecolor="#333", lw=0.7))
    ax.text(cx, cy, text, ha="center", va="center", fontsize=6)
    ax.annotate("", xy=(0.5, 0.84), xytext=(0.5, 0.77), arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#555"))
    ax.text(0.05, 0.05, "Cross-line transfer → supplementary only", fontsize=5.5, style="italic")
    ax.set_title("Evaluation regimes", fontsize=7)
    fig.subplots_adjust(left=0.04, right=0.96, top=0.94, bottom=0.04)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
