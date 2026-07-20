#!/usr/bin/env python3
"""Panel B — modular CPA schematic."""

from __future__ import annotations

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.panels_v2.export_panel import save_panel

STEM = "sec0_architecture"
LETTER = "B"
SLUG = "model_modules"


def _box(ax, xy, w, h, text, fc, ec="#333333"):
    ax.add_patch(FancyBboxPatch(xy, w, h, boxstyle="round,pad=0.02", linewidth=0.8, edgecolor=ec, facecolor=fc))
    ax.text(xy[0] + w / 2, xy[1] + h / 2, text, ha="center", va="center", fontsize=6)


def _arrow(ax, a, b):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=8, linewidth=0.8, color="#555"))


def build(assert_metrics: bool = True):
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=58))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    _box(ax, (0.04, 0.62), 0.18, 0.22, "Basal counts\nencoder", OKABE_ITO["sky_blue"])
    _box(ax, (0.30, 0.62), 0.16, 0.22, "Latent z", "#EEEEEE")
    _box(ax, (0.52, 0.72), 0.20, 0.18, "MoLFormer +\ndose scaler", OKABE_ITO["orange"])
    _box(ax, (0.52, 0.48), 0.20, 0.18, "MutationEmbedding\n(genotype/context)", OKABE_ITO["green"])
    _box(ax, (0.30, 0.28), 0.40, 0.16, "Composition +\ndisentanglement", "#EEEEEE")
    _box(ax, (0.30, 0.04), 0.40, 0.18, "NB decoder → ΔX", OKABE_ITO["blue"], OKABE_ITO["blue"])
    _arrow(ax, (0.22, 0.73), (0.30, 0.73))
    _arrow(ax, (0.46, 0.73), (0.52, 0.81))
    _arrow(ax, (0.46, 0.65), (0.52, 0.57))
    _arrow(ax, (0.38, 0.62), (0.38, 0.44))
    _arrow(ax, (0.50, 0.28), (0.50, 0.22))
    ax.set_title("Mutation-aware chemCPA", fontsize=7)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.9, bottom=0.04)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
