#!/usr/bin/env python3
"""Migrate figure exports to section-based stems and remove expired artifacts."""

from __future__ import annotations

import argparse
import pathlib
import shutil

from figure_registry import (
    FIGURE_EXTENSIONS,
    FIGURES,
    MAIN_DIR,
    MAIN_STEM_MIGRATION,
    MAIN_STEMS,
    RETIRED_STEMS,
    SUPP_DIR,
    SUPP_STEM_MIGRATION,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
CELL = FIGURES / "cell"
LEGACY = FIGURES / "legacy"
DEV = FIGURES / "dev"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Migrate figures to section-based layout.")
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def rename_group(stem: str, new_stem: str, src_dir: pathlib.Path, dst_dir: pathlib.Path, dry_run: bool) -> bool:
    moved = False
    for ext in FIGURE_EXTENSIONS:
        src = src_dir / f"{stem}.{ext}"
        if not src.exists():
            continue
        dst = dst_dir / f"{new_stem}.{ext}"
        if dry_run:
            print(f"would rename {src.relative_to(ROOT)} -> {dst.relative_to(ROOT)}")
        else:
            dst.parent.mkdir(parents=True, exist_ok=True)
            if dst.exists():
                dst.unlink()
            shutil.move(str(src), str(dst))
        moved = True
    cap = src_dir / f"{stem}_caption.md"
    if cap.exists():
        dst_cap = dst_dir / f"{new_stem}_caption.md"
        if dry_run:
            print(f"would rename {cap.relative_to(ROOT)} -> {dst_cap.relative_to(ROOT)}")
        else:
            dst_cap.parent.mkdir(parents=True, exist_ok=True)
            if dst_cap.exists():
                dst_cap.unlink()
            shutil.move(str(cap), str(dst_cap))
        moved = True
    return moved


def delete_path(path: pathlib.Path, dry_run: bool) -> None:
    if not path.exists():
        return
    if dry_run:
        print(f"would delete {path.relative_to(ROOT)}")
        return
    if path.is_dir():
        shutil.rmtree(path)
    else:
        path.unlink()


def delete_stem_everywhere(stem: str, dry_run: bool) -> None:
    for base in (FIGURES, CELL, LEGACY, DEV, MAIN_DIR, SUPP_DIR):
        if not base.exists():
            continue
        for ext in FIGURE_EXTENSIONS:
            delete_path(base / f"{stem}.{ext}", dry_run)
        delete_path(base / f"{stem}_caption.md", dry_run)


def remove_ds_store(base: pathlib.Path, dry_run: bool) -> None:
    if not base.exists():
        return
    for path in base.rglob(".DS_Store"):
        delete_path(path, dry_run)


def write_main_manifest(dry_run: bool) -> None:
    lines = [
        "# Main manuscript figure manifest",
        "",
        f"- Output directory: `madrix/results/figures/main`",
        f"- Main manuscript figures: {len(MAIN_STEMS)}",
        "",
        "## Section map",
        "| Section | Stem |",
        "|---------|------|",
        "| Overview | `sec0_architecture` |",
        "| §1 Chemistry (sci-Plex) | `sec1_sciplex_chemistry` |",
        "| §2 Genotype (Tahoe) | `sec2_tahoe_genotype` |",
        "| §3a Tissue cohort | `sec3a_maynard_cohort` |",
        "| §3b Tissue LOPO | `sec3b_maynard_lopo` |",
        "| §3c Tissue driver | `sec3c_maynard_driver` |",
        "",
        "## Files",
    ]
    for stem in MAIN_STEMS:
        lines.append(f"- `{stem}` (pdf/png/tiff)")
    path = MAIN_DIR / "MAIN_FIGURES_MANIFEST.md"
    if dry_run:
        print(f"would write {path.relative_to(ROOT)}")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    if not args.dry_run:
        MAIN_DIR.mkdir(parents=True, exist_ok=True)
        SUPP_DIR.mkdir(parents=True, exist_ok=True)

    # Migrate cell/ main figures -> main/ with section stems
    if CELL.exists():
        for old, new in MAIN_STEM_MIGRATION.items():
            rename_group(old, new, CELL, MAIN_DIR, args.dry_run)

    # Rename in-place if already under main/ with old stems
    for old, new in MAIN_STEM_MIGRATION.items():
        rename_group(old, new, MAIN_DIR, MAIN_DIR, args.dry_run)

    # Migrate supplementary figures
    if SUPP_DIR.exists():
        for old, new in SUPP_STEM_MIGRATION.items():
            rename_group(old, new, SUPP_DIR, SUPP_DIR, args.dry_run)
    if LEGACY.exists():
        for old, new in SUPP_STEM_MIGRATION.items():
            rename_group(old, new, LEGACY, SUPP_DIR, args.dry_run)

    # Remove expired legacy notebook exports and out-of-story figures
    for stem in RETIRED_STEMS:
        delete_stem_everywhere(stem, args.dry_run)

    remove_ds_store(FIGURES, args.dry_run)
    delete_path(LEGACY, args.dry_run)
    delete_path(DEV, args.dry_run)
    delete_path(CELL, args.dry_run)

    # Remove obsolete cell manifests
    for name in ("CELL_FIGURES_MANIFEST.md", "CELL_CAPTIONS_MANIFEST.json"):
        delete_path(FIGURES / name, args.dry_run)

    write_main_manifest(args.dry_run)
    print("figure reorganization complete")


if __name__ == "__main__":
    main()
