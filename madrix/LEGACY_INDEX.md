# Removed legacy artifacts

> **Historical ledger (2026-07-08).** These paths were deleted during legacy cleanup. **Do not recreate.** Canonical workflow: [`PROJECT_STATUS.md`](PROJECT_STATUS.md).

---

## Removed result folders and CSVs

| Removed path | Canonical replacement |
|--------------|----------------------|
| `results/tissue_maynard/` | `results/tissue_maynard_v2/`, `results/tissue_maynard_lopo/` |
| `results/phase2_fewshot.csv` | `results/tahoe15_fewshot_cv.csv` |
| `results/phase2b_a549.csv` | `results/tahoe15_fewshot_cv.csv` + `results/perline_ood_drug.csv` |
| `results/figures/dev/maynard_tissue_application.*` | `results/figures/main/sec3b_maynard_lopo` |

## Removed figure layout (2026-07-08 reorganization)

| Removed path / stem | Canonical replacement |
|---------------------|----------------------|
| `results/figures/cell/` | `results/figures/main/` (section-prefixed stems) |
| `results/figures/legacy/` | deleted; active supplements in `results/figures/supplementary/` |
| `fig1_architecture` | `sec0_architecture` |
| `sciplex_cell_figure` | `sec1_sciplex_chemistry` |
| `tahoe15_cv_figure` | `sec2_tahoe_genotype` |
| `maynard_scrna_story` | `sec3a_maynard_cohort` |
| `maynard_lopo_tissue_validation` | `sec3b_maynard_lopo` |
| `maynard_tissue_v2_celltype_driver` | `sec3c_maynard_driver` |
| `fig2_eval_accuracy` | `sec1_supp_eval_accuracy` |
| `fig_cs1_leaderboard` | `sec1_supp_leaderboard` |
| `fig_cs4_counterfactual` | `sec1_supp_ood_screen` |
| `fig_tahoe_T3_perline` | `sec2_supp_perline` |
| `fig_M1_transfer_matrix` | `sec2_supp_transfer_matrix` |
| `fig_M2_fewshot_mutation` | `sec2_supp_fewshot_mutation` |
| `fig_cs2_givinostat_hdac` | numbers cited in `sec1_sciplex_chemistry` |
| `fig_cs3_trametinib_kras` | removed from story (MEK hard case) |
| `fig1_train_dynamics`, `fig3_eval_latent` | superseded by scripted eval exports |
| `fig_tahoe_T1_overview`, `fig_M3_response_landscape` | superseded by `sec2_tahoe_genotype` |

## Removed superseded figures (pre-2026 notebook exports)

| Removed stem | Canonical replacement |
|--------------|----------------------|
| `fig_phase2_mutaware_a549` | `sec2_tahoe_genotype` |
| `fig_phase2b_continuous_a549` | `sec2_tahoe_genotype` |
| `fig_tahoe_T2_training` | `sec2_tahoe_genotype`, `TAHOE_15LINE_CV_REPORT.md` |

## Removed notebooks

| Removed path | Canonical replacement |
|--------------|----------------------|
| `notebooks/05_mutation_aware.ipynb` | `run_tahoe15_fewshot_cv.py` |
| `notebooks/06_mutation_continuous.ipynb` | `run_tahoe15_fewshot_cv.py` |
| `docs/tutorials/lung_cancer_mutation_aware_phase0b_materialize.ipynb` | `run_rematerialize.py` |
| `docs/tutorials/lung_cancer_mutation_aware_phase0b_shard_snapshot.ipynb` | `run_rematerialize.py` |
| `docs/tutorials/tahoe_sciplex_lung_breast_exploration.ipynb` | `modeling_story_sciplex_tahoe.md` |
| `docs/tutorials/gene_expression_exploration.ipynb` | `build_data_exploration_figures.py` |
| `docs/tutorials/gene_expression_lung_figures.ipynb` | `datasets/exploration/` |
| `docs/tutorials/lung_cancer_mutation_aware_train_on_gpu.md` | `madrix/` scripted workflows |

## Removed scripts

| Removed path | Canonical replacement |
|--------------|----------------------|
| `run_phase2_fewshot.py` | `run_tahoe15_fewshot_cv.py` |
| `run_maynard_tissue_model.py` | `run_maynard_tissue_v2_model.py`, `run_maynard_tissue_lopo_cv.py` |
| `plot_maynard_tissue_figures.py` | `plot_maynard_lopo_cell_figures.py`, `plot_maynard_tissue_v2_figures.py` |

## Retired headline numbers (do not re-cite)

| Retired claim | Canonical replacement |
|---------------|----------------------|
| 71% few-shot mutation win (4-target pilot) | **58.2%** — `tahoe15_fewshot_cv.csv` |
| V1 pooled tissue Pearson ΔX 0.1597 as headline | **0.3732** — LOPO pooled |

## Expired data (never on disk or already absent)

| Path | Replacement |
|------|-------------|
| `datasets/tahoe_lung_subset_sub.h5ad` | `datasets/tahoe_lung_full.h5ad` |
| `datasets/expr_features/` | `datasets/exploration/` |

## Smoke outputs (still blocked by verifier + `.gitignore`)

`results/tissue_maynard_smoke*`, `results/tissue_maynard_v2_smoke/`, `results/tahoe15_fewshot_cv_rich_smoke.csv`, etc.

## Optional local cache cleanup

```bash
rm -rf datasets/tahoe_shards/   # ~11 GB, when Tahoe rematerialization is done
```
