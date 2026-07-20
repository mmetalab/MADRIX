"""Supplementary §2 — latent ΔX UMAP (true vs predicted, colored by cell line)."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt
import numpy as np
import umap
from matplotlib.lines import Line2D

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import SUPP_DIR
from figures.data_loaders import RESULTS

STEM = "sec2_supp_latent_umap"

LINE_COLORS = [
    OKABE_ITO["blue"],
    OKABE_ITO["vermillion"],
    OKABE_ITO["green"],
    OKABE_ITO["orange"],
    OKABE_ITO["reddish_purple"],
    OKABE_ITO["sky_blue"],
    OKABE_ITO["yellow"],
    "#666666",
]


def _fit_umap(X: np.ndarray, seed: int = 0) -> np.ndarray:
    n = X.shape[0]
    n_neighbors = min(30, max(5, n // 10))
    reducer = umap.UMAP(n_neighbors=n_neighbors, min_dist=0.25, metric="cosine", random_state=seed)
    return reducer.fit_transform(X)


def build_figure():
    data = np.load(RESULTS / "m3_deltaX.npz", allow_pickle=True)
    trueX, labL = data["trueX"], data["labL"]
    predX, pL = data["predX"], data["pL"]
    set_cell_style()
    fig, axs = plt.subplots(1, 2, figsize=cell_figsize("full", height_mm=78))
    for ax, X, labels, title in [
        (axs[0], trueX, labL, "True ΔX (all lines)"),
        (axs[1], predX, pL, "Predicted ΔX (test lines)"),
    ]:
        coords = _fit_umap(X)
        uniq = sorted(set(labels))
        color_map = {line: LINE_COLORS[i % len(LINE_COLORS)] for i, line in enumerate(uniq)}
        for line in uniq:
            m = labels == line
            ax.scatter(coords[m, 0], coords[m, 1], s=4, c=[color_map[line]], alpha=0.65, linewidths=0)
        ax.set_title(title)
        ax.set_xticks([])
        ax.set_yticks([])
        handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=color_map[l], markersize=4, label=l) for l in uniq[:8]]
        if len(uniq) > 8:
            handles.append(Line2D([0], [0], marker="", color="w", label=f"+{len(uniq)-8} lines"))
        ax.legend(handles=handles, frameon=False, loc="upper right", fontsize=5, ncol=2)
    panel_label(axs[0], "A")
    panel_label(axs[1], "B")
    fig.subplots_adjust(wspace=0.28)
    return fig


def build_and_save(outdir: pathlib.Path = SUPP_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    fig = build_figure()
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths
