#!/usr/bin/env python3
"""Panel E — program score ridges by state."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.panels_v2.export_panel import save_panel
from figures.panels_v2.sec3a.maynard_shared import load_cohort_context
from figures.panels_v2.viz_utils import ridge_kde
from plot_maynard_scrna_story_figure import short_label

STEM = "sec3a_maynard_cohort"
LETTER = "E"
SLUG = "program_ridges"


def build(assert_metrics: bool = True):
    ctx = load_cohort_context()
    scores = ctx["cell_program_scores"]
    programs = ctx["programs"]
    states = scores["cell_state_clean"].astype(str).value_counts().head(6).index.tolist()
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=85))
    offset = 0
    colors = [OKABE_ITO["blue"], OKABE_ITO["green"], OKABE_ITO["orange"], OKABE_ITO["vermillion"]]
    for pi, program in enumerate(programs):
        if program not in scores.columns:
            continue
        for si, state in enumerate(states):
            vals = scores.loc[scores["cell_state_clean"].astype(str) == state, program].dropna().to_numpy()
            y_base = offset + si * 1.2
            ridge_kde(ax, vals, y_base, colors[pi % len(colors)], scale=0.9)
        ax.text(-0.02, offset + (len(states) - 1) * 1.2 / 2, short_label(program, 12),
                rotation=90, va="center", ha="right", fontsize=6)
        offset += len(states) * 1.2 + 0.8
    ax.set_yticks([i * 1.2 for i in range(len(states))])
    ax.set_yticklabels([short_label(s, 14) for s in states], fontsize=5)
    ax.set_xlabel("Mean log1p program score")
    ax.set_title("Malignant program ridges by state")
    fig.subplots_adjust(left=0.18, bottom=0.14, right=0.98, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
