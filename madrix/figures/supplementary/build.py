#!/usr/bin/env python3
"""Build all supplementary section figures with metric gates."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt

from cell_figure_style import save_cell_figure
from figure_registry import SUPP_DIR, SUPPLEMENTARY_STEMS
from figures.supplementary import (
    sec1_supp_effect_size,
    sec1_supp_eval_accuracy,
    sec1_supp_leaderboard,
    sec1_supp_ood_screen,
    sec1_supp_pathway_enrichment,
    sec1_supp_representation_ablation,
    sec1_supp_split_benchmark,
    sec2_supp_fewshot_mutation,
    sec2_supp_latent_umap,
    sec2_supp_perline,
    sec2_supp_transfer_matrix,
)

STEM_BUILDERS = {
    "sec1_supp_eval_accuracy": sec1_supp_eval_accuracy.build_and_save,
    "sec1_supp_leaderboard": sec1_supp_leaderboard.build_and_save,
    "sec1_supp_ood_screen": sec1_supp_ood_screen.build_and_save,
    "sec1_supp_split_benchmark": sec1_supp_split_benchmark.build_and_save,
    "sec1_supp_effect_size": sec1_supp_effect_size.build_and_save,
    "sec1_supp_pathway_enrichment": sec1_supp_pathway_enrichment.build_and_save,
    "sec1_supp_representation_ablation": sec1_supp_representation_ablation.build_and_save,
    "sec2_supp_perline": sec2_supp_perline.build_and_save,
    "sec2_supp_transfer_matrix": sec2_supp_transfer_matrix.build_and_save,
    "sec2_supp_fewshot_mutation": sec2_supp_fewshot_mutation.build_and_save,
    "sec2_supp_latent_umap": sec2_supp_latent_umap.build_and_save,
}


def build_all(outdir: pathlib.Path = SUPP_DIR, stems: list[str] | None = None, assert_metrics: bool = True) -> list[str]:
    outdir.mkdir(parents=True, exist_ok=True)
    stems = stems or list(SUPPLEMENTARY_STEMS)
    built = []
    for stem in stems:
        if stem not in STEM_BUILDERS:
            print(f"skip unknown supplementary stem: {stem}")
            continue
        STEM_BUILDERS[stem](outdir=outdir, assert_metrics=assert_metrics)
        built.append(stem)
        print(f"built {stem}")
    manifest = outdir / "SUPPLEMENTARY_FIGURES_MANIFEST.md"
    lines = [
        "# Supplementary figure exports (Cell dimensions)",
        "",
        f"- Graphical Cell-width export count: {len(built)}",
        "- S1 and S6-S8 are table/report supplements listed in `../../../SUPPLEMENTARY_FIGURES_CELL.md`.",
        "- New §1 benchmark panels: split benchmark, effect size, pathway ORA, representation ablation.",
        "",
    ]
    for stem in built:
        lines.append(f"- `{stem}` (pdf/png/tiff)")
    manifest.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return built


if __name__ == "__main__":
    build_all()
