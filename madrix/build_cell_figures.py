#!/usr/bin/env python3
"""Build Cell Press-aligned publication figures (thin wrapper → figures/build_all.py)."""

from __future__ import annotations

import argparse
import subprocess
import sys
import warnings

from figure_registry import MAIN_DIR

ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build all Cell-style figure exports.")
    p.add_argument("--outdir", type=__import__("pathlib").Path, default=MAIN_DIR)
    return p.parse_args()


def main() -> None:
    warnings.warn(
        "build_cell_figures.py is deprecated; use figures/build_all.py --main-only",
        DeprecationWarning,
        stacklevel=1,
    )
    args = parse_args()
    cmd = [sys.executable, str(ROOT / "madrix" / "figures" / "build_all.py"), "--main-only", "--main-dir", str(args.outdir)]
    subprocess.run(cmd, check=True, cwd=ROOT / "madrix")


if __name__ == "__main__":
    main()
