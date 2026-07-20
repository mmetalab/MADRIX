#!/usr/bin/env python3
"""Panel B — driver-match paired dots."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from cell_figure_style import OKABE_ITO, cell_figsize, set_cell_style
from figures.data_loaders import load_v2_predictions
from figures.panels_v2.export_panel import save_panel

STEM = "sec3c_maynard_driver"
LETTER = "B"
SLUG = "driver_match_dots"


def build(assert_metrics: bool = True):
    pred = load_v2_predictions().copy()
    pred["driver_matched_drug"] = pred["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])
    rows = []
    for driver, sub in pred.groupby("primary_driver_gene", observed=True):
        matched = sub[sub["driver_matched_drug"]]
        other = sub[~sub["driver_matched_drug"]]
        if matched.empty:
            continue
        rows.append({"driver": driver, "matched": matched["response_score"].median(),
                     "other": other["response_score"].median() if len(other) else np.nan})
    df = __import__("pandas").DataFrame(rows).sort_values("matched")
    set_cell_style()
    fig, ax = plt.subplots(figsize=cell_figsize("one_col", height_mm=78))
    y = np.arange(len(df))
    for yi, (_, row) in enumerate(df.iterrows()):
        ax.plot([row["other"], row["matched"]], [yi, yi], color="#777777", lw=0.9)
        if np.isfinite(row["other"]):
            ax.scatter(row["other"], yi, s=28, color=OKABE_ITO["sky_blue"], zorder=2)
        ax.scatter(row["matched"], yi, s=32, color=OKABE_ITO["orange"], zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(df["driver"])
    ax.set_xlabel("Median predicted response score")
    ax.set_title("Driver-matched vs off-target")
    ax.scatter([], [], s=14, color=OKABE_ITO["sky_blue"], label="Off-target")
    ax.scatter([], [], s=16, color=OKABE_ITO["orange"], label="Matched")
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    fig.subplots_adjust(left=0.16, bottom=0.12, right=0.98, top=0.9)
    return fig


def build_and_save(assert_metrics: bool = True):
    fig = build(assert_metrics=assert_metrics)
    paths = save_panel(fig, STEM, LETTER, SLUG)
    plt.close(fig)
    return paths
