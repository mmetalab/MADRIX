#!/usr/bin/env python3
"""Panel B — EMT joint scatter with marginals."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import compute_snapshot_metrics, load_lopo_bio
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline
from figures.panels_v2.export_panel import save_panel

STEM = "sec3b_maynard_lopo"
LETTER = "B"
SLUG = "emt_joint"


def build(assert_metrics: bool = True):
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("emt_program_pred_obs_r_driver_matched", snap["emt_program_pred_obs_r_driver_matched"])
    bio = load_lopo_bio()
    matched = bio[bio["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])].copy()
    x = matched["pred_prog_EMT"].to_numpy(dtype=float)
    y = matched["obs_prog_EMT"].to_numpy(dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    r = float(snap["emt_program_pred_obs_r_driver_matched"])
    set_cell_style()
    fig = plt.figure(figsize=cell_figsize("one_col", height_mm=78))
    gs = fig.add_gridspec(2, 2, width_ratios=[4, 1], height_ratios=[1, 4], wspace=0.05, hspace=0.05)
    ax_top = fig.add_subplot(gs[0, 0])
    ax_main = fig.add_subplot(gs[1, 0])
    ax_right = fig.add_subplot(gs[1, 1])
    ax_top.hist(x, bins=12, color=OKABE_ITO["sky_blue"], alpha=0.7)
    ax_top.set_xticks([])
    ax_top.set_yticks([])
    ax_right.hist(y, bins=12, orientation="horizontal", color=OKABE_ITO["green"], alpha=0.7)
    ax_right.set_xticks([])
    ax_right.set_yticks([])
    ax_main.scatter(x, y, s=14, color=OKABE_ITO["blue"], alpha=0.65, linewidth=0)
    lims = [min(x.min(), y.min()) - 0.05, max(x.max(), y.max()) + 0.05]
    ax_main.plot(lims, lims, "--", color="#888888", lw=0.7)
    if len(x) > 2:
        slope, intercept, _, _, _ = stats.linregress(x, y)
        xs = np.linspace(lims[0], lims[1], 50)
        ax_main.plot(xs, slope * xs + intercept, color=OKABE_ITO["vermillion"], lw=0.9)
    ax_main.set_xlim(lims)
    ax_main.set_ylim(lims)
    ax_main.set_xlabel("Predicted EMT program")
    ax_main.set_ylabel("Observed EMT program")
    ax_main.set_title("EMT program concordance (driver-matched)")
    annotate_headline(ax_main, f"Pearson r = {r:.4f}")
    fig.subplots_adjust(left=0.14, bottom=0.12, right=0.96, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
