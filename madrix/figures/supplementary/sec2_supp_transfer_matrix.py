"""Supplementary §2 — cross-line transfer matrix."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt

from cell_figure_style import save_cell_figure
from figure_registry import SUPP_DIR
from figures.data_loaders import compute_snapshot_metrics
from figures.metrics_contract import assert_approx
from plot_supplementary_figures import RES, build_fig_M1_transfer_matrix

STEM = "sec2_supp_transfer_matrix"


def build_figure():
    return build_fig_M1_transfer_matrix(RES / "transfer_matrix.csv")


def build_and_save(outdir: pathlib.Path = SUPP_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    if assert_metrics:
        snap = compute_snapshot_metrics()
        assert_approx("transfer_offdiag_logfc_median", snap["transfer_offdiag_logfc_median"], tol=0.05)
    fig = build_figure()
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths
