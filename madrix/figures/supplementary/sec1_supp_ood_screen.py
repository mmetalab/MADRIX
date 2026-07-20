"""Supplementary §1 — OOD effect screen."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt

from cell_figure_style import save_cell_figure
from figure_registry import SUPP_DIR
from figures.data_loaders import compute_snapshot_metrics
from figures.metrics_contract import assert_approx
from plot_supplementary_figures import RES, build_fig_cs4_counterfactual

STEM = "sec1_supp_ood_screen"


def build_figure():
    return build_fig_cs4_counterfactual(RES / "metrics.csv")


def build_and_save(outdir: pathlib.Path = SUPP_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    if assert_metrics:
        snap = compute_snapshot_metrics()
        assert_approx("ood_effect_magnitude_pearson_r", snap["ood_effect_magnitude_pearson_r"])
    fig = build_figure()
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths
