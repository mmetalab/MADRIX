"""Supplementary §1 — eval accuracy panels."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt

from cell_figure_style import save_cell_figure
from figure_registry import SUPP_DIR
from plot_supplementary_figures import RES, build_fig2_eval_accuracy

STEM = "sec1_supp_eval_accuracy"


def build_figure():
    return build_fig2_eval_accuracy(RES / "metrics.csv")


def build_and_save(outdir: pathlib.Path = SUPP_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    fig = build_figure()
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths
