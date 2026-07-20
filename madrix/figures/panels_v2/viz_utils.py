"""Shared visualization helpers for panel-first figures."""

from __future__ import annotations

import numpy as np
from scipy import stats


def half_violin(ax, data: np.ndarray, pos: float, width: float = 0.35, color: str = "#56B4E9") -> None:
    data = data[np.isfinite(data)]
    if len(data) < 2:
        return
    kde = stats.gaussian_kde(data)
    y = np.linspace(data.min(), data.max(), 80)
    dens = kde(y)
    dens = dens / dens.max() * width
    ax.fill_betweenx(y, pos, pos + dens, color=color, alpha=0.55, linewidth=0)
    ax.plot(pos + dens, y, color="#555555", lw=0.5)


def ridge_kde(ax, data: np.ndarray, y_base: float, color: str, scale: float = 1.0) -> None:
    data = data[np.isfinite(data)]
    if len(data) < 2:
        return
    kde = stats.gaussian_kde(data)
    xs = np.linspace(data.min(), data.max(), 120)
    dens = kde(xs)
    dens = dens / dens.max() * scale
    ax.fill_between(xs, y_base, y_base + dens, color=color, alpha=0.65, linewidth=0)
    ax.plot(xs, y_base + dens, color="#333333", lw=0.5)
