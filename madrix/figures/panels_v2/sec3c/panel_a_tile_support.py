#!/usr/bin/env python3
"""Panel A — driver × state support tiles."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import cell_figsize, set_cell_style
from figures.data_loaders import load_v2_support
from figures.panels_v2.export_panel import save_panel

STEM = "sec3c_maynard_driver"
LETTER = "A"
SLUG = "tile_support"


def _short(v: object, n: int = 14) -> str:
    t = str(v).replace("Interferon/MHC-II (I)", "IFN/MHC")
    return t if len(t) <= n else t[: n - 1] + "."


def build(assert_metrics: bool = True):
    support = load_v2_support()
    keep = support[support["n_tn_cells"] >= 8].copy()
    states = keep.groupby("cell_state_clean", observed=True)["n_tn_cells"].sum().sort_values(ascending=False).head(8).index
    sub = keep[keep["cell_state_clean"].isin(states)]
    mat_n = sub.pivot_table(index="primary_driver_gene", columns="cell_state_clean", values="n_tn_cells", aggfunc="sum", fill_value=0)
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=85))
    ax.set_xlim(-0.5, mat_n.shape[1] - 0.5)
    ax.set_ylim(-0.5, mat_n.shape[0] - 0.5)
    ax.invert_yaxis()
    for i, drv in enumerate(mat_n.index):
        for j, st in enumerate(mat_n.columns):
            n = int(mat_n.loc[drv, st])
            intensity = min(1.0, n / max(mat_n.values.max(), 1))
            ax.add_patch(plt.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, facecolor=plt.cm.Blues(0.2 + 0.7 * intensity), edgecolor="#333", lw=0.5))
            ax.text(j, i, str(n), ha="center", va="center", fontsize=6)
    ax.set_xticks(np.arange(mat_n.shape[1]))
    ax.set_xticklabels([_short(c) for c in mat_n.columns], rotation=55, ha="right", fontsize=5)
    ax.set_yticks(np.arange(mat_n.shape[0]))
    ax.set_yticklabels(mat_n.index)
    ax.set_title("TN malignant support (cell count)")
    fig.subplots_adjust(left=0.12, bottom=0.28, right=0.98, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
