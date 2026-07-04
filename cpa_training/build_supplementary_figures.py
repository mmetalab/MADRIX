#!/usr/bin/env python3
"""Build supplementary Cell-width figures from existing result tables."""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_OUTDIR = ROOT / "cpa_training" / "results" / "figures" / "supplementary"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build supplementary figure exports.")
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", action="append", default=[])
    return p.parse_args()


def main() -> None:
    args = parse_args()
    cmd = [sys.executable, str(ROOT / "cpa_training" / "plot_supplementary_figures.py"), "--outdir", str(args.outdir)]
    if args.stem:
        for s in args.stem:
            cmd.extend(["--stem", s])
    subprocess.run(cmd, check=True, cwd=ROOT / "cpa_training")


if __name__ == "__main__":
    main()
