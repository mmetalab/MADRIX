# Modeling evaluation — figure index (sci-Plex 3 + Tahoe-100M)

All modeling/evaluation figures, grouped by dataset and axis. Each has a `.png` + `.pdf` + `_caption.md`. Data-exploration figures are separate: [`../../../datasets/exploration/`](../../../datasets/exploration/). Plan: [`../../RESULTS_PLAN.md`](../../RESULTS_PLAN.md). Full narrative: [`../../TAHOE_RESULTS_PACK.md`](../../TAHOE_RESULTS_PACK.md), [`../../../docs/tutorials/modeling_story_sciplex_tahoe.md`](../../../docs/tutorials/modeling_story_sciplex_tahoe.md).

## A. sci-Plex 3 A549 — chemical axis (OOD-drug)
| Figure | Content | Headline result |
|---|---|---|
| `fig1_train_dynamics` | converged training curves | val R²(mean) 0.87 (epoch 119) |
| `fig2_eval_accuracy` | per-split R²(mean/var/logFC), top-N DEG | OOD-drug logFC R² median **+0.56** |
| `fig3_eval_latent` | basal/after latent UMAPs, disentanglement | drug-resolved latent |
| `fig_cs1_leaderboard` | 24 lung-relevant drugs ranked | HDAC inhibitors top |
| `fig_cs2_givinostat_hdac` | OOD HDAC-i deep dive | logFC R² **0.86** (success) |
| `fig_cs3_trametinib_kras` | OOD MEK-i deep dive | logFC R² −0.28 (hard case) |
| `fig_cs4_counterfactual` | in-silico screen, 12 OOD drugs | effect-magnitude r **0.97** |

Metrics: `../metrics.csv`.

## B. Tahoe lung — held-out-line & per-line
| Figure | Content | Headline result |
|---|---|---|
| `fig_tahoe_T1_overview` | dataset overview (lines, genotypes, UMAP, drugs) | 15 lines, 40.7k cells |
| `fig_tahoe_T2_training` | held-out-A549 training dynamics (3 arms) | baseline > cluster > continuous |
| `fig_phase2b_continuous_a549` | zero-shot held-out A549 | genotype conditioning **hurts** (R²logFC −0.49→−1.46) |
| `fig_tahoe_T3_perline` | per-line in-line OOD-drug (14 lines) | 10/14 lines positive; seeing line flips A549 +0.67 |
| `fig_phase2_mutaware_a549` | *superseded* (thin-data attempt) | kept for record |

Metrics: `../phase2b_a549.csv`, `../perline_ood_drug.csv`.

## C. Tahoe lung — cross-line transfer (mutation-aware)
| Figure | Content | Headline result |
|---|---|---|
| `fig_M1_transfer_matrix` | 14×14 single-source transfer | effect doesn't transfer; genotype-similarity rejected (ρ=−0.11) |
| `fig_M2_fewshot_mutation` | few-shot: mutation vs free embedding | mutation **beats** free **58.2%** (all-target CV); A549 flip −0.98→+0.29 |
| `fig_M3_response_landscape` | ΔX UMAP true vs predicted | predictions preserve line identity (**82%** vs 7% chance) |

Metrics: `../transfer_matrix.csv`, `../phase2_fewshot.csv`, `../m3_deltaX.npz`. Plan: [`../../CROSSLINE_TRANSFER_PLAN.md`](../../CROSSLINE_TRANSFER_PLAN.md).

## D. Maynard tissue — LOPO application (Cell Figure 4–5)
| Figure | Content | Headline result |
|---|---|---|
| `maynard_lopo_tissue_validation` | LOPO summary, state heatmap, programs, TH226 genes | pooled Pearson **0.37**; TH226 strict **0.42** |
| `maynard_tissue_v2_celltype_driver` | support, driver-match, programs, TX validation | EMT program r ≈ **0.83** |
| `maynard_scrna_story` | tumor annotation, drivers, malignant states | 7 patients, 4 drivers |

Reports: `../tissue_maynard_lopo/MAYNARD_LOPO_*`, `RESULTS_SECTIONS_CELL.md`.

## Cell manuscript map
Full five-figure results narrative: [`../../RESULTS_SECTIONS_CELL.md`](../../RESULTS_SECTIONS_CELL.md), draft with limitations: [`../../MANUSCRIPT_RESULTS_DRAFT.md`](../../MANUSCRIPT_RESULTS_DRAFT.md).

**Cell exports** (`cell/`): `fig1_architecture`, `sciplex_cell_figure`, `tahoe15_cv_figure`, `maynard_scrna_story`, `maynard_lopo_tissue_validation`, `maynard_tissue_v2_celltype_driver`. Build: `python cpa_training/build_cell_figures.py`. Captions: `build_cell_figure_captions.py`. Manifest: `cell/CELL_FIGURES_MANIFEST.md`.

## One-line summary
**Chemical axis (sci-Plex 3):** benchmark-level, strong OOD-drug generalization. **Genotypic axis (Tahoe):** zero-shot genotype synthesis fails, but **few-shot mutation-aware cross-line transfer helps** (structure right, magnitude limited by 14-line diversity).
