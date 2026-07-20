#!/usr/bin/env python3
"""Build all primary data-exploration figures (E1, E2a/b, E3, E3b).

Canonical entry point for the exploration phase. Writes:

  datasets/exploration/dataset_summary.csv
  datasets/exploration/primary/fig_E*.{pdf,png,tiff}
"""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

import anndata as ad
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
DEFAULT_OUTDIR = ROOT / "datasets" / "exploration"
DEFAULT_SCIPLEX = ROOT / "datasets" / "sciplex3_a549_cpa.h5ad"
DEFAULT_TAHOE = ROOT / "datasets" / "tahoe_lung_full.h5ad"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build exploration-phase figures (E1–E3).")
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--skip-e1", action="store_true")
    p.add_argument("--skip-e2", action="store_true")
    p.add_argument("--skip-e3", action="store_true")
    return p.parse_args()


def fmt_values(values, unit: str) -> str:
    vals = [f"{float(v):g}" for v in sorted(float(v) for v in values)]
    return ",".join(vals) + f" {unit}"


def write_dataset_summary(outdir: pathlib.Path) -> None:
    rows = []
    specs = [
        ("sci-Plex 3 (A549)", DEFAULT_SCIPLEX, "cell_line", "nM", "control"),
        ("Tahoe-100M (lung)", DEFAULT_TAHOE, "cell_name", "uM", None),
    ]
    for dataset, path, line_col, dose_unit, control_label in specs:
        if not path.exists():
            print(f"skip summary for missing data: {path}", flush=True)
            continue
        adata = ad.read_h5ad(path, backed="r")
        obs = adata.obs
        if control_label is None:
            controls = int((obs["dose_value"].astype(float) == 0).sum())
        else:
            controls = int((obs["drug"].astype(str) == control_label).sum())
        rows.append(
            {
                "dataset": dataset,
                "cells": int(adata.n_obs),
                "genes": int(adata.n_vars),
                "cell_lines": int(obs[line_col].nunique(dropna=True)),
                "drugs": int(obs["drug"].nunique(dropna=True)),
                "doses": int(obs["dose_value"].nunique(dropna=True)),
                "controls": controls,
                "dose_values": fmt_values(obs["dose_value"].dropna().unique(), dose_unit),
            }
        )
        adata.file.close()
    if rows:
        path = outdir / "dataset_summary.csv"
        pd.DataFrame(rows).to_csv(path, index=False)
        print(f"wrote {path}", flush=True)


def run(script: str, *extra: str) -> None:
    cmd = [sys.executable, str(HERE / script), *extra]
    print(f"running: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True, cwd=HERE)


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    primary = args.outdir / "primary"
    primary.mkdir(parents=True, exist_ok=True)
    write_dataset_summary(args.outdir)
    if not args.skip_e1:
        run("plot_E1_mutation_status.py", "--outdir", str(primary))
    if not args.skip_e2:
        run("plot_E2_drug_functions.py", "--outdir", str(primary))
    if not args.skip_e3:
        run("plot_E3_expression_cells.py", "--outdir", str(primary))
        run("plot_E3_response_umap.py", "--outdir", str(primary))
    print("exploration figures complete", flush=True)


if __name__ == "__main__":
    main()
