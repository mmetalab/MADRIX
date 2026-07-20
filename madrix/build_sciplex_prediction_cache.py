#!/usr/bin/env python3
"""Cache per-condition Pearson/R² metrics and Givinostat logFC vectors from Phase-C checkpoint."""

from __future__ import annotations

import pathlib
import sys

sys.dont_write_bytecode = True

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "madrix"))

from figures.prediction_utils import (  # noqa: E402
    GIVINOSTAT_CACHE,
    PER_CONDITION_CACHE,
    _write_per_condition_cache,
    drug_logfc_vectors,
)


def main() -> None:
    print("Writing per-condition metrics cache...", flush=True)
    df = _write_per_condition_cache(n_top=20)
    print(f"  {PER_CONDITION_CACHE} ({len(df)} rows)")
    print("Writing Givinostat logFC cache...", flush=True)
    drug_logfc_vectors("Givinostat (ITF2357)", dose=10000.0, n_top=50)
    print(f"  {GIVINOSTAT_CACHE}")


if __name__ == "__main__":
    main()
