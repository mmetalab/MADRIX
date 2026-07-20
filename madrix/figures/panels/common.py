"""Shared panel helpers."""

from __future__ import annotations

import matplotlib.axes


def annotate_headline(ax: matplotlib.axes.Axes, text: str, y: float = 0.96) -> None:
    ax.text(
        0.02,
        y,
        text,
        transform=ax.transAxes,
        fontsize=7,
        va="top",
        ha="left",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "#cccccc", "alpha": 0.92},
    )


def bar_value_labels(
    ax: matplotlib.axes.Axes,
    values: list[float],
    x: list[float] | range,
    fmt: str = "{:.4f}",
    dy: float = 0.02,
) -> None:
    for xi, val in zip(x, values):
        if not (val == val):  # skip NaN
            continue
        ax.text(
            xi,
            val + (dy if val >= 0 else -dy),
            fmt.format(val),
            ha="center",
            va="bottom" if val >= 0 else "top",
            fontsize=6,
        )
