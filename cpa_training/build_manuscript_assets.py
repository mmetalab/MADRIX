#!/usr/bin/env python3
"""Orchestrate manuscript-ready figure, caption, and report assets."""

from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys
from datetime import datetime, timezone

ROOT = pathlib.Path(__file__).resolve().parents[1]
CPA = ROOT / "cpa_training"
DEFAULT_CELL_DIR = CPA / "results" / "figures" / "cell"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build manuscript asset bundle.")
    p.add_argument("--cell-dir", type=pathlib.Path, default=DEFAULT_CELL_DIR)
    p.add_argument("--skip-validation", action="store_true", help="Skip LOPO/CV report rebuilds")
    p.add_argument("--skip-figures", action="store_true")
    p.add_argument("--skip-captions", action="store_true")
    p.add_argument("--skip-supplementary", action="store_true")
    return p.parse_args()


def run(script: str, *extra: str) -> None:
    cmd = [sys.executable, str(CPA / script), *extra]
    print(f"running: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True, cwd=CPA)


def collect_claims() -> dict:
    claims = {
        "sci_plex_ood_logfc_median": "~0.56",
        "tahoe_mutation_win_rate": "58.2%",
        "lopo_pooled_pearson_deltaX": "0.37",
        "lopo_strict_th226_osimertinib_pearson": "0.42",
        "emt_program_pred_obs_r": "0.83",
        "th248_best_state_pearson": "0.53",
    }
    cv_path = CPA / "results" / "tahoe15_fewshot_cv.csv"
    if cv_path.exists():
        import pandas as pd

        df = pd.read_csv(cv_path)
        if "mutation_win" in df.columns:
            claims["tahoe_mutation_win_rate"] = f"{100 * df['mutation_win'].mean():.1f}%"
    return claims


def main() -> None:
    args = parse_args()
    args.cell_dir.mkdir(parents=True, exist_ok=True)

    if not args.skip_validation:
        run("build_maynard_lopo_state_validation.py")
        run("build_maynard_lopo_biological_insights.py")
        run("build_tahoe15_cv_report.py")

    if not args.skip_figures:
        run("build_cell_figures.py", "--outdir", str(args.cell_dir))

    if not args.skip_captions:
        run("build_cell_figure_captions.py", "--cell-dir", str(args.cell_dir))

    if not args.skip_supplementary:
        screen_csv = CPA / "results" / "sciplex_ood_screen.csv"
        if not screen_csv.exists():
            run("build_sciplex_ood_screen.py")
        run("build_supplementary_figures.py")
        run("reorganize_figure_exports.py")

    figures = sorted(p.name for p in args.cell_dir.glob("*.pdf"))
    captions = sorted(p.name for p in args.cell_dir.glob("*_caption.md"))
    key_csvs = [
        "results/metrics.csv",
        "results/tahoe15_fewshot_cv.csv",
        "results/tissue_maynard_lopo/lopo_cv_summary.csv",
        "results/tissue_maynard_lopo/lopo_state_validation.csv",
        "results/tissue_maynard_lopo/lopo_biological_gene_programs.csv",
    ]
    key_csvs = [p for p in key_csvs if (CPA / p).exists()]

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "cell_figure_dir": str(args.cell_dir.relative_to(ROOT)),
        "figures_pdf": figures,
        "captions_md": captions,
        "key_csvs": key_csvs,
        "manuscript_text": [
            "MANUSCRIPT_RESULTS_DRAFT.md",
            "RESULTS_SECTIONS_CELL.md",
            "SUPPLEMENTARY_FIGURES_CELL.md",
        ],
        "quantitative_claims": collect_claims(),
    }
    manifest_path = CPA / "MANUSCRIPT_ASSETS_MANIFEST.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {manifest_path}")
    print("Manuscript bundle complete.")


if __name__ == "__main__":
    main()
