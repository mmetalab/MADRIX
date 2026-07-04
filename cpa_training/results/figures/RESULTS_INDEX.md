# Modeling evaluation — figure index (sci-Plex 3 + Tahoe-100M)

Figures are grouped by role. **Main manuscript** exports live in [`cell/`](cell/); **supplementary** Cell-width re-exports in [`supplementary/`](supplementary/); **legacy** notebook originals in [`legacy/`](legacy/).

Plan: [`../../RESULTS_PLAN.md`](../../RESULTS_PLAN.md). **Project report:** [`../../PROJECT_REPORT.md`](../../PROJECT_REPORT.md).

## Main manuscript (`cell/`)

| Figure | Content | Headline |
|---|---|---|
| `fig1_architecture` | data + model + eval schematic | 3 training axes |
| `sciplex_cell_figure` | sci-Plex OOD benchmark | OOD logFC median **+0.56** |
| `tahoe15_cv_figure` | transfer matrix + few-shot CV | mutation win **58.2%** |
| `maynard_scrna_story` | tumor cohort overview | 7 patients, 4 drivers |
| `maynard_lopo_tissue_validation` | LOPO + state validation | Pearson **0.37** |
| `maynard_tissue_v2_celltype_driver` | driver-match + programs | EMT r ≈ **0.83** |

Build: `python cpa_training/build_cell_figures.py`

## A. sci-Plex 3 A549 — chemical axis (supplementary / legacy)

| Figure | Location | Content |
|---|---|---|
| `fig2_eval_accuracy` | supplementary | per-split R² boxplots |
| `fig_cs1_leaderboard` | supplementary | 24 lung-relevant drugs |
| `fig_cs4_counterfactual` | supplementary | OOD effect screen |
| `fig1_train_dynamics` | legacy | training curves |
| `fig3_eval_latent` | legacy | latent UMAP |
| `fig_cs2_givinostat_hdac` | legacy | OOD HDAC deep dive |
| `fig_cs3_trametinib_kras` | legacy | OOD MEK hard case |

Metrics: `../metrics.csv`.

## B. Tahoe lung — held-out-line & per-line

| Figure | Location | Content |
|---|---|---|
| `fig_tahoe_T3_perline` | supplementary | per-line OOD-drug (14 lines) |
| `fig_tahoe_T1_overview` | legacy | dataset overview |
| `fig_tahoe_T2_training` | legacy | held-out-A549 training |
| `fig_phase2b_continuous_a549` | legacy | zero-shot held-out A549 |
| `fig_phase2_mutaware_a549` | legacy | *superseded* thin-data attempt |

## C. Tahoe lung — cross-line transfer

| Figure | Location | Content |
|---|---|---|
| `fig_M1_transfer_matrix` | supplementary | 14×14 transfer matrix |
| `fig_M2_fewshot_mutation` | supplementary | few-shot free vs mutation |
| `fig_M3_response_landscape` | legacy | ΔX UMAP |

Metrics: `../transfer_matrix.csv`, `../tahoe15_fewshot_cv.csv`, `../perline_ood_drug.csv`.

## D. Dev / archived

| Figure | Location | Notes |
|---|---|---|
| `maynard_tissue_application` | dev | V1 pooled tissue (superseded by LOPO) |
| `maynard_tissue_v2_celltype_driver_smoke` | dev | smoke test |

## Cell manuscript map

[`../../RESULTS_SECTIONS_CELL.md`](../../RESULTS_SECTIONS_CELL.md), [`../../MANUSCRIPT_RESULTS_DRAFT.md`](../../MANUSCRIPT_RESULTS_DRAFT.md), [`../../SUPPLEMENTARY_FIGURES_CELL.md`](../../SUPPLEMENTARY_FIGURES_CELL.md).

## One-line summary

**Chemical axis (sci-Plex 3):** benchmark-level OOD-drug generalization. **Genotypic axis (Tahoe):** zero-shot fails; **few-shot mutation-aware transfer helps** (58.2% win). **Tissue (Maynard):** LOPO validation with program-level concordance.
