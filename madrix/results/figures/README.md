# Results figures — modeling provenance

This folder is organized into two tiers:

| Directory | Purpose |
|-----------|---------|
| [`main/`](main/) | **Main manuscript** figures (6 Cell-width exports, section-prefixed stems) |
| [`supplementary/`](supplementary/) | **Supplementary** figures re-exported at Cell dimensions from CSV tables |

Full index: [`RESULTS_INDEX.md`](RESULTS_INDEX.md). Cell manuscript map: [`../../RESULTS_SECTIONS_CELL.md`](../../RESULTS_SECTIONS_CELL.md).

## Section naming

| Section | Main stem | Story |
|---------|-----------|-------|
| §0 Overview | `sec0_architecture` | Data + model schematic |
| §1 Chemistry | `sec1_sciplex_chemistry` | sci-Plex 3 A549 OOD drugs |
| §2 Genotype | `sec2_tahoe_genotype` | Tahoe per-line OOD + few-shot CV |
| §3a Tissue cohort | `sec3a_maynard_cohort` | Maynard scRNA-seq cohort |
| §3b Tissue LOPO | `sec3b_maynard_lopo` | Leave-one-patient-out validation |
| §3c Tissue driver | `sec3c_maynard_driver` | Driver-matched predictions |

## Build commands

```bash
# Main manuscript figures (main/)
python madrix/build_cell_figures.py

# Supplementary re-exports + folder cleanup
python madrix/build_supplementary_figures.py
python madrix/reorganize_figure_exports.py

# Full bundle
python madrix/build_manuscript_assets.py
```

## sci-Plex 3 A549 — chemical axis (§1)

Dataset: `datasets/sciplex3_a549_cpa.h5ad` — 243,373 cells × 5,000 HVG, A549 only.

Headline:
- Held-out-drug OOD logFC R² median = **0.5599**
- OOD HDAC exemplars: Pracinostat **0.9630**, Dacinostat **0.9333**, Givinostat **0.8617**
- In-silico OOD-drug effect ranking r = **0.9668**

Main figure: `main/sec1_sciplex_chemistry`. Supplementary: `sec1_supp_eval_accuracy`, `sec1_supp_leaderboard`, `sec1_supp_ood_screen`.

## Tahoe-100M lung — genotypic and cross-line axis (§2)

Dataset: `datasets/tahoe_lung_full.h5ad` — 40,707 cells, 15 lung lines.

Headline:
- Per-line OOD-drug: 10/14 lines positive median logFC R² (A549 **0.674**)
- Few-shot mutation-aware CV: mutation beats free on **58.2%** of 1,460 paired target-drug comparisons (median Δ R²_logFC **0.1498**)
- Single-source transfer (supplementary only): off-diagonal logFC R² median **-5.4224**

Main figure: `main/sec2_tahoe_genotype`. Supplementary: `sec2_supp_perline`, `sec2_supp_transfer_matrix`, `sec2_supp_fewshot_mutation`.

## Maynard tissue — LOPO application (§3)

Main figures: `main/sec3a_maynard_cohort`, `main/sec3b_maynard_lopo`, `main/sec3c_maynard_driver`.

LOPO pooled Pearson ΔX **0.3732**; EMT program r **0.8247**.
