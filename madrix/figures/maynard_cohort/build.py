#!/usr/bin/env python3
"""Build Maynard cohort figure (6-panel scRNA-seq story)."""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

CPA = pathlib.Path(__file__).resolve().parents[2]
ROOT = CPA.parent


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", type=pathlib.Path, required=True)
    p.add_argument("--stem", default="sec3a_maynard_cohort")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    cmd = [
        sys.executable,
        str(CPA / "plot_maynard_scrna_story_figure.py"),
        "--outdir",
        str(args.outdir),
        "--stem",
        args.stem,
    ]
    subprocess.run(cmd, check=True, cwd=CPA)


if __name__ == "__main__":
    main()
