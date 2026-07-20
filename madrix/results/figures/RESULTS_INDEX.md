## Methods draft

[`../../MANUSCRIPT_METHODS_DRAFT.md`](../../MANUSCRIPT_METHODS_DRAFT.md)

# Modeling evaluation — figure index (sci-Plex 3 + Tahoe-100M)

> **Status note (2026-07-08).** Standalone panels in `panels/` are the primary manuscript artifacts; composite exports in `main/` remain for reference.

Figures use **section-prefixed stems**. **Standalone panels** (primary, for manual assembly) live in [`panels/`](panels/). **Composite main** exports in [`main/`](main/); **supplementary** in [`supplementary/`](supplementary/).

Plan: [`../../RESULTS_PLAN.md`](../../RESULTS_PLAN.md). **Project report:** [`../../PROJECT_REPORT.md`](../../PROJECT_REPORT.md).

## Interactive dashboard

Summary CSV: [`../modeling_summary.csv`](../modeling_summary.csv) (from `python madrix/build_modeling_summary.py`).

Notebook gallery (metrics gate + figure previews): [`../../visualize_modeling_results.ipynb`](../../visualize_modeling_results.ipynb).

## Standalone panels (`panels/`) — primary artifacts

Build: `python madrix/figures/panels_v2/build_all_panels.py`

| Section | Stem | Panels | Suggested assembly order |
|---|---|---|---|
| §0 | `sec0_architecture` | A swimlane · B model · C eval tree | A → B → C |
| §1 | `sec1_sciplex_chemistry` | A violin · B MoA rank · C HDAC dumbbell · D bubble screen | A,B top · C,D bottom |
| §2 | `sec2_tahoe_genotype` | A dot-strip · B slopegraph · C raincloud · D tertile win | A,B top · C,D bottom |
| §3a | `sec3a_maynard_cohort` | A–F UMAP/markers/ridges/TX | 3×2 grid A–F |
| §3b | `sec3b_maynard_lopo` | A forest · B EMT joint · C heatmap · D TH226 lollipop | A,B top · C,D bottom |
| §3c | `sec3c_maynard_driver` | A tiles · B driver dots · C programs · D strict/pooled | A,B top · C,D bottom |

Each stem folder contains `PANEL_INDEX.md` and `captions/*.md` with biological meaning.

## Main manuscript composites (`main/`)

| Section | Stem | Content | Headline |
|---|---|---|---|
| §0 | `sec0_architecture` | data + model + eval schematic | 3 training axes |
| §1 | `sec1_sciplex_chemistry` | sci-Plex OOD benchmark | OOD logFC median **0.5599** |
| §2 | `sec2_tahoe_genotype` | per-line OOD + few-shot CV | mutation win **58.2%**; A549 per-line **0.674** |
| §3a | `sec3a_maynard_cohort` | tumor cohort scRNA-seq | patient/state UMAPs, markers, programs |
| §3b | `sec3b_maynard_lopo` | LOPO + state validation | Pearson **0.3732** |
| §3c | `sec3c_maynard_driver` | driver-match + programs | EMT r **0.8247** |

Build composites: `python madrix/build_cell_figures.py`

## §1 Chemistry — supplementary

| Stem | Content |
|---|---|
| `sec1_supp_eval_accuracy` | per-split R² boxplots |
| `sec1_supp_leaderboard` | 24 lung-relevant drugs |
| `sec1_supp_ood_screen` | OOD effect screen |
| `sec1_supp_split_benchmark` | R² + Pearson logFC by split (Random / Valid / OOD) |
| `sec1_supp_effect_size` | OOD accuracy vs perturbation effect magnitude |
| `sec1_supp_pathway_enrichment` | Givinostat OOD gene logFC + Hallmark ORA |
| `sec1_supp_representation_ablation` | MoLFormer vs Morgan fingerprint (OOD) |

Metrics: `../metrics.csv`.

## §2 Genotype — supplementary

| Stem | Content |
|---|---|
| `sec2_supp_perline` | per-line OOD-drug (14 lines) |
| `sec2_supp_transfer_matrix` | 14×14 transfer matrix |
| `sec2_supp_fewshot_mutation` | few-shot free vs mutation |
| `sec2_supp_latent_umap` | true vs predicted ΔX UMAP by cell line |

Metrics: `../transfer_matrix.csv`, `../tahoe15_fewshot_cv.csv`, `../perline_ood_drug.csv`.

## Cell manuscript map

[`../../RESULTS_SECTIONS_CELL.md`](../../RESULTS_SECTIONS_CELL.md), [`../../MANUSCRIPT_RESULTS_DRAFT.md`](../../MANUSCRIPT_RESULTS_DRAFT.md), [`../../SUPPLEMENTARY_FIGURES_CELL.md`](../../SUPPLEMENTARY_FIGURES_CELL.md).

## One-line summary

**Chemical axis (sci-Plex 3):** benchmark-level OOD-drug generalization (OOD HDAC class). **Genotypic axis (Tahoe):** per-line OOD models work (10/14 lines); **few-shot mutation-aware conditioning helps** on the target line (58.2% win). **Tissue (Maynard):** conventional scRNA-seq cohort + LOPO program-level validation.

## Retired (removed)

Legacy notebook exports (`fig1_train_dynamics`, `fig3_eval_latent`, `fig_cs2_givinostat_hdac`, `fig_cs3_trametinib_kras`, `fig_tahoe_T1_overview`, `fig_M3_response_landscape`) and the old `main/` / `legacy/` folder layout. See [`../../LEGACY_INDEX.md`](../../LEGACY_INDEX.md).


### Standalone result panels (sci-Plex + Tahoe)

```bash
/opt/miniconda3/envs/cpa/bin/python madrix/figures/panels_v2/build_all_panels.py --stem sec1_sciplex_chemistry --stem sec2_tahoe_genotype
```

- `panels/sec1_sciplex_chemistry/` — panels A–F
- `panels/sec2_tahoe_genotype/` — panels A–F
