#!/usr/bin/env python3
"""Build all main and supplementary manuscript figures."""

from __future__ import annotations

import argparse
import pathlib
import sys

CPA = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CPA))

from figure_registry import MAIN_DIR, MAIN_STEMS, SUPP_DIR, SUPPLEMENTARY_STEMS
from figures import sec0_architecture, sec1_sciplex_chemistry, sec2_tahoe_genotype
from figures import sec3a_maynard_cohort, sec3b_maynard_lopo, sec3c_maynard_driver
from figures.qa_report import write_report
from figures.supplementary.build import build_all as build_supplementary

MAIN_BUILDERS = {
    "sec0_architecture": sec0_architecture.build_and_save,
    "sec1_sciplex_chemistry": sec1_sciplex_chemistry.build_and_save,
    "sec2_tahoe_genotype": sec2_tahoe_genotype.build_and_save,
    "sec3a_maynard_cohort": sec3a_maynard_cohort.build_and_save,
    "sec3b_maynard_lopo": sec3b_maynard_lopo.build_and_save,
    "sec3c_maynard_driver": sec3c_maynard_driver.build_and_save,
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build manuscript figures (verification-first).")
    p.add_argument("--main-dir", type=pathlib.Path, default=MAIN_DIR)
    p.add_argument("--supp-dir", type=pathlib.Path, default=SUPP_DIR)
    p.add_argument("--main-only", action="store_true")
    p.add_argument("--supp-only", action="store_true")
    p.add_argument("--stem", action="append", default=[])
    p.add_argument("--no-assert", action="store_true", help="Skip metric drift assertions")
    return p.parse_args()


def write_main_manifest(outdir: pathlib.Path, stems: list[str]) -> None:
    lines = [
        "# Main manuscript figure manifest",
        "",
        f"- Output directory: `madrix/results/figures/main`",
        f"- Main manuscript figures: {len(stems)}",
        "",
        "## Section map",
        "| Section | Stem |",
        "|---------|------|",
        "| Overview | `sec0_architecture` |",
        "| §1 Chemistry | `sec1_sciplex_chemistry` |",
        "| §2 Genotype | `sec2_tahoe_genotype` |",
        "| §3a Cohort | `sec3a_maynard_cohort` |",
        "| §3b LOPO | `sec3b_maynard_lopo` |",
        "| §3c Driver | `sec3c_maynard_driver` |",
        "",
        "## Files",
    ]
    for stem in stems:
        lines.append(f"- `{stem}` (pdf/png/tiff)")
    (outdir / "MAIN_FIGURES_MANIFEST.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    assert_metrics = not args.no_assert
    built_main: list[str] = []

    if not args.supp_only:
        main_stems = args.stem or list(MAIN_STEMS)
        for stem in main_stems:
            if stem not in MAIN_BUILDERS:
                print(f"skip unknown main stem: {stem}")
                continue
            MAIN_BUILDERS[stem](outdir=args.main_dir, assert_metrics=assert_metrics)
            built_main.append(stem)
            print(f"built main {stem}")
        write_main_manifest(args.main_dir, built_main)

    if not args.main_only:
        supp_stems = [s for s in (args.stem or []) if s in SUPPLEMENTARY_STEMS] or None
        build_supplementary(outdir=args.supp_dir, stems=supp_stems, assert_metrics=assert_metrics)

    report = write_report()
    print(f"wrote {report}")
    print("figure build complete.")


if __name__ == "__main__":
    main()
