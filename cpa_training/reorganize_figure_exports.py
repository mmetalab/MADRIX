#!/usr/bin/env python3
"""Reorganize figure exports: archive legacy notebook outputs, isolate dev/smoke builds."""

from __future__ import annotations

import argparse
import pathlib
import shutil

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIGURES = ROOT / "cpa_training" / "results" / "figures"
CELL = FIGURES / "cell"
LEGACY = FIGURES / "legacy"
SUPP = FIGURES / "supplementary"
DEV = FIGURES / "dev"

LEGACY_STEMS = [
    "fig1_train_dynamics",
    "fig2_eval_accuracy",
    "fig3_eval_latent",
    "fig_cs1_leaderboard",
    "fig_cs2_givinostat_hdac",
    "fig_cs3_trametinib_kras",
    "fig_cs4_counterfactual",
    "fig_tahoe_T1_overview",
    "fig_tahoe_T2_training",
    "fig_tahoe_T3_perline",
    "fig_phase2_mutaware_a549",
    "fig_phase2b_continuous_a549",
    "fig_M1_transfer_matrix",
    "fig_M2_fewshot_mutation",
    "fig_M3_response_landscape",
]

DEV_CELL_STEMS = [
    "maynard_tissue_v2_celltype_driver_smoke",
    "maynard_tissue_application",
]

MAIN_CELL_STEMS = [
    "fig1_architecture",
    "sciplex_cell_figure",
    "tahoe15_cv_figure",
    "maynard_scrna_story",
    "maynard_lopo_tissue_validation",
    "maynard_tissue_v2_celltype_driver",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Clean and reorganize figure folder layout.")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--skip-legacy-move", action="store_true")
    p.add_argument("--skip-dev-move", action="store_true")
    return p.parse_args()


def move_group(stem: str, src_dir: pathlib.Path, dst_dir: pathlib.Path, dry_run: bool) -> list[str]:
    moved = []
    for ext in ("pdf", "png", "tiff", "tif"):
        src = src_dir / f"{stem}.{ext}"
        if src.exists():
            dst = dst_dir / f"{stem}.{ext}"
            if dry_run:
                print(f"would move {src.relative_to(ROOT)} -> {dst.relative_to(ROOT)}")
            else:
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(src), str(dst))
            moved.append(stem)
    cap = src_dir / f"{stem}_caption.md"
    if cap.exists():
        dst_cap = dst_dir / f"{stem}_caption.md"
        if dry_run:
            print(f"would move {cap.relative_to(ROOT)} -> {dst_cap.relative_to(ROOT)}")
        else:
            dst_cap.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(cap), str(dst_cap))
    return moved


def remove_ds_store(base: pathlib.Path, dry_run: bool) -> None:
    for path in base.rglob(".DS_Store"):
        if dry_run:
            print(f"would delete {path.relative_to(ROOT)}")
        else:
            path.unlink()


def write_manifest(dry_run: bool) -> None:
    lines = [
        "# Cell figure export manifest",
        "",
        f"- Output directory: `cpa_training/results/figures/cell`",
        f"- Main manuscript figures: {len(MAIN_CELL_STEMS)}",
        "",
        "## Main figures",
    ]
    for stem in MAIN_CELL_STEMS:
        lines.append(f"- `{stem}` (pdf/png/tiff)")
    lines.extend(["", "## Archived elsewhere", "- Legacy notebook exports: `../legacy/`", "- Supplementary Cell re-exports: `../supplementary/`", "- Dev/smoke builds: `../dev/`"])
    path = CELL / "CELL_FIGURES_MANIFEST.md"
    if dry_run:
        print(f"would write {path.relative_to(ROOT)}")
    else:
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    for d in (LEGACY, SUPP, DEV):
        if not args.dry_run:
            d.mkdir(parents=True, exist_ok=True)

    if not args.skip_legacy_move:
        for stem in LEGACY_STEMS:
            move_group(stem, FIGURES, LEGACY, args.dry_run)

    if not args.skip_dev_move:
        for stem in DEV_CELL_STEMS:
            move_group(stem, CELL, DEV, args.dry_run)

    remove_ds_store(FIGURES, args.dry_run)
    write_manifest(args.dry_run)
    print("figure cleanup complete")


if __name__ == "__main__":
    main()
