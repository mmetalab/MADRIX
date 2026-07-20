#!/usr/bin/env python3
"""Panel D — canonical marker dotplot."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import cell_figsize, set_cell_style
from figures.panels_v2.export_panel import save_panel
from figures.panels_v2.sec3a.maynard_shared import load_cohort_context
from plot_maynard_scrna_story_figure import plot_marker_dotplot

STEM = "sec3a_maynard_cohort"
LETTER = "D"
SLUG = "marker_dotplot"


def build(assert_metrics: bool = True):
    ctx = load_cohort_context()
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=85))
    plot_marker_dotplot(ax, ctx["mean_df"], ctx["pct_df"])
    ax.set_title("Canonical marker dotplot")
    fig.subplots_adjust(left=0.14, bottom=0.22, right=0.98, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
