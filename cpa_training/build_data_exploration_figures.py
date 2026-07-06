#!/usr/bin/env python3
"""Build all data-exploration figures (E1 mutation, E2 drugs, E3 expression)."""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_OUTDIR = ROOT / "datasets" / "exploration"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build data-exploration figures.")
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--skip-e1", action="store_true")
    p.add_argument("--skip-e2", action="store_true")
    p.add_argument("--skip-e3", action="store_true")
    return p.parse_args()


def run(script: str, *extra: str) -> None:
    cmd = [sys.executable, str(ROOT / "cpa_training" / script), *extra]
    print(f"running: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT / "cpa_training")


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    if not args.skip_e1:
        run("plot_E1_mutation_status.py", "--outdir", str(args.outdir))
    if not args.skip_e2:
        run("plot_E2_drug_functions.py", "--outdir", str(args.outdir))
    if not args.skip_e3:
        run("plot_E3_expression_cells.py", "--outdir", str(args.outdir))
    print("data exploration figures complete")


if __name__ == "__main__":
    main()
