"""Figure style helpers for Cell Press and Nature journal layouts."""

from __future__ import annotations

import pathlib
from typing import Iterable

import matplotlib as mpl

MM_PER_INCH = 25.4

# Cell Press column widths (mm).
CELL_WIDTHS_MM = {
    "one_col": 85,
    "one_and_half_col": 114,
    "full": 174,
}

# Nature journal column widths (mm): single ≈ half page, double ≈ full page.
NATURE_WIDTHS_MM = {
    "single": 89,
    "double": 183,
}

# Shared exploration-figure typography (Nature: ≥5 pt at final size; maximize at 7).
EXPLORATION_FONT_PT = 7.0
EXPLORATION_ANNOTATION_PT = 6.0
EXPLORATION_PANEL_PT = 8.0

OKABE_ITO = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky_blue": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "reddish_purple": "#CC79A7",
}

# Nature Publishing Group / Cell Press palette.
CELL_PALETTE = {
    "blue": "#3C5488",
    "red": "#E64B35",
    "cyan": "#4DBBD5",
    "green": "#00A087",
    "gray": "#8491B4",
}

# Extended NPG / Cell Press categorical hues (base palette + harmonized tints/shades).
CELL_CATEGORICAL: tuple[str, ...] = (
    CELL_PALETTE["blue"],
    CELL_PALETTE["red"],
    CELL_PALETTE["cyan"],
    CELL_PALETTE["green"],
    CELL_PALETTE["gray"],
    "#607190",
    "#F39B7F",
    "#7CC6DE",
    "#33BFA0",
    "#A5AFC8",
    "#2A3A5C",
    "#B83525",
    "#369AB0",
    "#007A66",
    "#6B7594",
    "#91A0BF",
)


def cell_categorical_colors(n: int) -> list[str]:
    """Return ``n`` distinct colors for categorical plots (Cell/NPG extended set)."""
    if n <= 0:
        return []
    base = CELL_CATEGORICAL
    return [base[i % len(base)] for i in range(n)]


def mm_to_in(mm: float) -> float:
    return mm / MM_PER_INCH


def cell_figsize(width: str = "full", height_mm: float | None = None, aspect: float = 0.62):
    """Return a matplotlib figsize tuple using Cell Press width conventions."""
    if width not in CELL_WIDTHS_MM:
        raise ValueError(f"Unknown width {width!r}; choose one of {sorted(CELL_WIDTHS_MM)}")
    width_in = mm_to_in(CELL_WIDTHS_MM[width])
    height_in = mm_to_in(height_mm) if height_mm is not None else width_in * aspect
    return width_in, height_in


def cell_half_col_mm() -> float:
    """Half-column width (Cell single column, 85 mm); use as square panel height."""
    return float(CELL_WIDTHS_MM["one_col"])


def cell_panel_grid_figsize(nrows: int, ncols: int, panel_mm: float | None = None) -> tuple[float, float]:
    """Figsize for a grid of square panels, each panel_mm × panel_mm (default: one_col)."""
    if nrows < 1 or ncols < 1:
        raise ValueError("nrows and ncols must be ≥ 1")
    panel_mm = panel_mm if panel_mm is not None else cell_half_col_mm()
    return mm_to_in(panel_mm * ncols), mm_to_in(panel_mm * nrows)


def nature_figsize(width: str = "double", height_mm: float | None = None, aspect: float = 0.45):
    """Return a matplotlib figsize tuple using Nature single/double column widths.

    ``width`` is ``\"single\"`` (89 mm, half page) or ``\"double\"`` (183 mm, full page).
    """
    if width not in NATURE_WIDTHS_MM:
        raise ValueError(f"Unknown width {width!r}; choose one of {sorted(NATURE_WIDTHS_MM)}")
    width_in = mm_to_in(NATURE_WIDTHS_MM[width])
    height_in = mm_to_in(height_mm) if height_mm is not None else width_in * aspect
    return width_in, height_in


def set_cell_style(font_size: float = EXPLORATION_FONT_PT, line_width: float = 0.75) -> None:
    """Apply compact, final-print-size matplotlib defaults (Nature/Cell-compatible)."""
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": font_size,
            "axes.labelsize": font_size,
            "axes.titlesize": font_size,
            "xtick.labelsize": font_size,
            "ytick.labelsize": font_size,
            "legend.fontsize": font_size,
            "legend.title_fontsize": font_size,
            "figure.titlesize": font_size,
            "axes.linewidth": line_width,
            "lines.linewidth": line_width,
            "patch.linewidth": line_width,
            "xtick.major.width": line_width,
            "ytick.major.width": line_width,
            "xtick.major.size": 2.5,
            "ytick.major.size": 2.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def panel_label(ax, label: str, x: float = -0.12, y: float = 1.05, size: float = EXPLORATION_PANEL_PT):
    """Place a capital panel label relative to an axis."""
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontweight="bold",
        fontsize=size,
    )


def save_cell_figure(
    fig,
    stem: str,
    outdir: pathlib.Path | str = "output/figures/cell",
    formats: Iterable[str] = ("pdf", "png"),
    dpi: int = 300,
    bbox_inches: str | None = "tight",
) -> list[pathlib.Path]:
    """Save one figure in review and production-friendly formats."""
    out = pathlib.Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for fmt in formats:
        suffix = fmt.lower().lstrip(".")
        path = out / f"{stem}.{suffix}"
        kwargs = dict(dpi=dpi, facecolor="white")
        if bbox_inches is not None:
            kwargs["bbox_inches"] = bbox_inches
        if suffix in {"tif", "tiff"}:
            kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(path, **kwargs)
        paths.append(path)
    return paths
