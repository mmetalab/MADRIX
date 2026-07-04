# Results figures — modeling provenance

This folder is organized into four tiers:

| Directory | Purpose |
|-----------|---------|
| [`cell/`](cell/) | **Main manuscript** figures (6 Cell-width exports) |
| [`supplementary/`](supplementary/) | **Supplementary** figures re-exported at Cell dimensions from CSV tables |
| [`legacy/`](legacy/) | Original notebook exports (archived; pre-Cell sizing) |
| [`dev/`](dev/) | Smoke-test and superseded dev builds |

Full index: [`RESULTS_INDEX.md`](RESULTS_INDEX.md). Cell manuscript map: [`../../RESULTS_SECTIONS_CELL.md`](../../RESULTS_SECTIONS_CELL.md).

## Build commands

```bash
# Main manuscript figures (cell/)
python cpa_training/build_cell_figures.py

# Supplementary re-exports + folder cleanup
python cpa_training/build_supplementary_figures.py
python cpa_training/reorganize_figure_exports.py

# Full bundle
python cpa_training/build_manuscript_assets.py
```

## sci-Plex 3 A549 — chemical axis

Dataset: `datasets/sciplex3_a549_cpa.h5ad` — 243,373 cells × 5,000 HVG, A549 only.

Headline:
- Held-out-drug OOD logFC R² median = **+0.56**
- Givinostat OOD HDAC-i logFC R² = **0.86**; Trametinib OOD MEK-i logFC R² = **−0.28**
- In-silico OOD-drug effect ranking r = **0.97**

Main figure: `cell/sciplex_cell_figure`. Legacy/supplementary: `fig2_eval_accuracy`, `fig_cs1_leaderboard`, `fig_cs4_counterfactual` (in `legacy/` or `supplementary/`).

## Tahoe-100M lung — genotypic and cross-line axis

Dataset: `datasets/tahoe_lung_full.h5ad` — 40,707 cells, 15 lung lines.

Headline:
- Per-line OOD-drug: 10/14 lines positive median logFC R²
- Single-source transfer: off-diagonal logFC R² near zero
- Few-shot mutation-aware CV: mutation beats free on **58.2%** of conditions

Main figure: `cell/tahoe15_cv_figure`. Supplementary: `fig_tahoe_T3_perline`, `fig_M1_transfer_matrix`, `fig_M2_fewshot_mutation`.

## Maynard tissue — LOPO application

Main figures: `cell/maynard_scrna_story`, `cell/maynard_lopo_tissue_validation`, `cell/maynard_tissue_v2_celltype_driver`.

LOPO pooled Pearson ΔX **0.37**; EMT program r ≈ **0.83**.
