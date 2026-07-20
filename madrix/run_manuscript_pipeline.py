#!/usr/bin/env python3
"""Run evaluation pipeline, build figures, captions, and verify manuscript assets."""

from __future__ import annotations

import argparse
import subprocess
import sys

sys.dont_write_bytecode = True

ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]
MADRIX_DIR = ROOT / "madrix"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Full manuscript evaluation + figure pipeline.")
    p.add_argument("--figures-only", action="store_true", help="Skip eval stages; plot from existing CSVs")
    p.add_argument("--skip-phase-c", action="store_true")
    p.add_argument("--skip-sciplex-screen", action="store_true")
    p.add_argument("--skip-tahoe", action="store_true")
    p.add_argument("--skip-tissue", action="store_true")
    p.add_argument("--skip-reports", action="store_true")
    p.add_argument("--skip-figures", action="store_true")
    p.add_argument("--skip-captions", action="store_true")
    p.add_argument("--skip-verify", action="store_true")
    p.add_argument("--predict-only", action="store_true", help="Regenerate metrics.csv from Phase-C checkpoint without retraining")
    return p.parse_args()


def run(script: str, *extra: str) -> None:
    import os

    env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}
    cmd = [sys.executable, str(MADRIX_DIR / script), *extra]
    print(f"running: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True, cwd=MADRIX_DIR, env=env)


def gate_metrics() -> None:
    from verify_results_snapshot import compute_manifest_claims, compute_snapshot_metrics

    metrics = compute_snapshot_metrics()
    claims = compute_manifest_claims(metrics)
    print("headline metrics gate:", claims)


def main() -> None:
    args = parse_args()

    if not args.figures_only:
        if not args.skip_phase_c:
            if args.predict_only:
                run("run_phase_c_predict_only.py")
            else:
                run("run_phase_c.py")
        if not args.skip_sciplex_screen:
            run("build_sciplex_ood_screen.py")
        if not args.skip_tahoe:
            run("run_perline.py")
            run("run_transfer_matrix.py")
            run("run_tahoe15_fewshot_cv.py")
        if not args.skip_tissue:
            run("run_maynard_tissue_v2_model.py")
            run("run_maynard_tissue_lopo_cv.py")
        if not args.skip_reports:
            run("build_maynard_lopo_state_validation.py")
            run("build_maynard_lopo_biological_insights.py")
            run("build_tahoe15_cv_report.py")
        gate_metrics()

    if not args.skip_figures:
        run("figures/build_all.py")
    if not args.skip_captions:
        run("build_cell_figure_captions.py")
    if not args.skip_verify:
        import shutil

        for cache in MADRIX_DIR.rglob("__pycache__"):
            shutil.rmtree(cache, ignore_errors=True)
        run("verify_results_snapshot.py")
    print("manuscript pipeline complete.")


if __name__ == "__main__":
    main()
