#!/usr/bin/env python3
"""Orchestrate manuscript-ready figure, caption, and report assets."""

from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys
from datetime import datetime, timezone

sys.dont_write_bytecode = True

from figure_registry import MAIN_DIR, MAIN_STEMS, SUPP_DIR, SUPPLEMENTARY_STEMS
from verify_results_snapshot import compute_manifest_claims

ROOT = pathlib.Path(__file__).resolve().parents[1]
MADRIX_DIR = ROOT / "madrix"
DEFAULT_MAIN_DIR = MAIN_DIR


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build manuscript asset bundle.")
    p.add_argument("--main-dir", type=pathlib.Path, default=DEFAULT_MAIN_DIR)
    p.add_argument("--cell-dir", type=pathlib.Path, default=None, help="Deprecated alias for --main-dir")
    p.add_argument("--skip-validation", action="store_true", help="Skip LOPO/CV report rebuilds")
    p.add_argument("--skip-figures", action="store_true")
    p.add_argument("--skip-captions", action="store_true")
    p.add_argument("--skip-supplementary", action="store_true")
    p.add_argument("--skip-result-verification", action="store_true", help="Skip final result snapshot verifier")
    return p.parse_args()


def run(script: str, *extra: str) -> None:
    cmd = [sys.executable, str(MADRIX_DIR / script), *extra]
    print(f"running: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True, cwd=MADRIX_DIR)


def display_path(path: pathlib.Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path.resolve())


def main() -> None:
    args = parse_args()
    main_dir = (args.cell_dir or args.main_dir).resolve()
    main_dir.mkdir(parents=True, exist_ok=True)

    if not args.skip_validation:
        run("build_maynard_lopo_state_validation.py")
        run("build_maynard_lopo_biological_insights.py")
        run("build_tahoe15_cv_report.py")

    if not args.skip_figures:
        run("figures/build_all.py", "--main-dir", str(main_dir))

    if not args.skip_captions:
        run("build_cell_figure_captions.py", "--main-dir", str(main_dir))

    if not args.skip_supplementary:
        screen_csv = MADRIX_DIR / "results" / "sciplex_ood_screen.csv"
        if not screen_csv.exists():
            run("build_sciplex_ood_screen.py")
        run("figures/build_all.py", "--supp-only")

    existing_pdfs = {p.stem: p.name for p in main_dir.glob("*.pdf")}
    existing_captions = {p.name.removesuffix("_caption.md"): p.name for p in main_dir.glob("*_caption.md")}
    ordered_stems = [stem for stem in MAIN_STEMS if stem in existing_pdfs]
    ordered_stems.extend(sorted(set(existing_pdfs) - set(ordered_stems)))
    figures = [existing_pdfs[stem] for stem in ordered_stems]
    captions = [existing_captions[stem] for stem in ordered_stems if stem in existing_captions]
    captions.extend(name for stem, name in sorted(existing_captions.items()) if stem not in ordered_stems)
    key_csvs = [
        "results/metrics.csv",
        "results/tahoe15_fewshot_cv.csv",
        "results/tissue_maynard_lopo/lopo_cv_summary.csv",
        "results/tissue_maynard_lopo/lopo_state_validation.csv",
        "results/tissue_maynard_lopo/lopo_biological_gene_programs.csv",
    ]
    key_csvs = [p for p in key_csvs if (MADRIX_DIR / p).exists()]

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "main_figure_dir": display_path(main_dir),
        "figures_pdf": figures,
        "captions_md": captions,
        "key_csvs": key_csvs,
        "manuscript_text": [
            "MANUSCRIPT_RESULTS_DRAFT.md",
            "RESULTS_SECTIONS_CELL.md",
            "SUPPLEMENTARY_FIGURES_CELL.md",
        ],
        "quantitative_claims": compute_manifest_claims(),
    }
    manifest_path = MADRIX_DIR / "MANUSCRIPT_ASSETS_MANIFEST.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {manifest_path}")
    if not args.skip_result_verification:
        run("verify_results_snapshot.py", "--main-dir", str(main_dir))
    print("Manuscript bundle complete.")


if __name__ == "__main__":
    main()
