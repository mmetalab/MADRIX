#!/usr/bin/env python3
"""Figure 4 — Maynard cohort scRNA-seq (delegates to cohort plot helpers)."""

from __future__ import annotations

import pathlib
import subprocess
import sys

from figure_registry import MAIN_DIR

STEM = "sec3a_maynard_cohort"
CPA = pathlib.Path(__file__).resolve().parents[1]


def build_and_save(outdir: pathlib.Path = MAIN_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    """Build cohort figure via refactored entry point (same panels as legacy script)."""
    cmd = [
        sys.executable,
        str(CPA / "figures" / "maynard_cohort" / "build.py"),
        "--outdir",
        str(outdir),
        "--stem",
        STEM,
    ]
    subprocess.run(cmd, check=True, cwd=CPA)
    return sorted(outdir.glob(f"{STEM}.*"))


if __name__ == "__main__":
    for p in build_and_save():
        print(f"wrote {p}")
