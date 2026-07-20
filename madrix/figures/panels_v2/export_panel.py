"""Save standalone panel figures at Cell Press widths."""

from __future__ import annotations

import pathlib

from cell_figure_style import save_cell_figure

ROOT = pathlib.Path(__file__).resolve().parents[3]
PANELS_ROOT = ROOT / "madrix" / "results" / "figures" / "panels"


def panel_filename(letter: str, slug: str) -> str:
    return f"{letter.upper()}_{slug}"


def panel_outdir(stem: str) -> pathlib.Path:
    return PANELS_ROOT / stem


def save_panel(fig, stem: str, letter: str, slug: str, width_key: str = "one_col") -> list[pathlib.Path]:
    outdir = panel_outdir(stem)
    outdir.mkdir(parents=True, exist_ok=True)
    name = panel_filename(letter, slug)
    return save_cell_figure(fig, name, outdir=outdir)
