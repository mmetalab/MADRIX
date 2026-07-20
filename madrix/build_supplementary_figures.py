#!/usr/bin/env python3
"""Build supplementary Cell-width figures (thin wrapper → figures/supplementary/build.py)."""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys
import warnings

from figure_registry import SUPP_DIR

ROOT = pathlib.Path(__file__).resolve().parents[1]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build supplementary figure exports.")
    p.add_argument("--outdir", type=pathlib.Path, default=SUPP_DIR)
    p.add_argument("--stem", action="append", default=[])
    return p.parse_args()


def main() -> None:
    warnings.warn(
        "build_supplementary_figures.py is deprecated; use figures/build_all.py --supp-only",
        DeprecationWarning,
        stacklevel=1,
    )
    args = parse_args()
    cmd = [sys.executable, str(ROOT / "madrix" / "figures" / "build_all.py"), "--supp-only", "--supp-dir", str(args.outdir)]
    for s in args.stem:
        cmd.extend(["--stem", s])
    subprocess.run(cmd, check=True, cwd=ROOT / "madrix")


if __name__ == "__main__":
    main()
