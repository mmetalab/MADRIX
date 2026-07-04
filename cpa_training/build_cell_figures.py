#!/usr/bin/env python3
"""Build Cell Press-aligned publication figures from existing result tables."""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_OUTDIR = ROOT / "cpa_training" / "results" / "figures" / "cell"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build all Cell-style figure exports.")
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--skip-tahoe-cv", action="store_true")
    p.add_argument("--skip-maynard-v2", action="store_true")
    p.add_argument("--skip-maynard-story", action="store_true")
    p.add_argument("--skip-maynard-lopo", action="store_true")
    p.add_argument("--include-maynard-v1", action="store_true", help="Also export legacy V1 tissue figure to cell/")
    p.add_argument("--skip-fig1", action="store_true")
    p.add_argument("--skip-sciplex", action="store_true")
    return p.parse_args()


def run_script(script: str, *extra: str) -> None:
    cmd = [sys.executable, str(ROOT / "cpa_training" / script), *extra]
    print(f"running: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT / "cpa_training")


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    if not args.skip_fig1:
        run_script("plot_fig1_architecture.py", "--outdir", str(args.outdir))
    if not args.skip_sciplex:
        run_script("plot_sciplex_cell_figure.py", "--outdir", str(args.outdir))
    if not args.skip_tahoe_cv:
        run_script(
            "plot_tahoe15_cv_figures.py",
            "--outdir",
            str(args.outdir),
        )
    if not args.skip_maynard_v2:
        run_script(
            "plot_maynard_tissue_v2_figures.py",
            "--outdir",
            str(args.outdir),
        )
    if not args.skip_maynard_story:
        run_script(
            "plot_maynard_scrna_story_figure.py",
            "--outdir",
            str(args.outdir),
        )
    if not args.skip_maynard_lopo:
        run_script(
            "plot_maynard_lopo_cell_figures.py",
            "--outdir",
            str(args.outdir),
        )
    if args.include_maynard_v1:
        run_script(
            "plot_maynard_tissue_figures.py",
            "--outdir",
            str(args.outdir),
        )

    index_path = ROOT / "cpa_training" / "results" / "figures" / "cell" / "CELL_FIGURES_MANIFEST.md"
    main_stems = [
        "fig1_architecture",
        "sciplex_cell_figure",
        "tahoe15_cv_figure",
        "maynard_scrna_story",
        "maynard_lopo_tissue_validation",
        "maynard_tissue_v2_celltype_driver",
    ]
    stems = [s for s in main_stems if (args.outdir / f"{s}.pdf").exists()]
    lines = [
        "# Cell figure export manifest",
        "",
        f"- Output directory: `{args.outdir.relative_to(ROOT)}`",
        f"- Figures: {len(stems)}",
        "",
    ]
    for stem in stems:
        lines.append(f"- `{stem}` (pdf/png/tiff)")
    index_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {index_path}")


if __name__ == "__main__":
    main()
