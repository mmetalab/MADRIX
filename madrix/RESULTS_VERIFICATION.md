# Results verification snapshot

Last checked: 2026-07-08.

This file records the current headline claims, their exact source files, and the filters used to verify them. It is meant to prevent stale pilot numbers from replacing the canonical IMPACT result set. **Authoritative status entry point:** [`PROJECT_STATUS.md`](PROJECT_STATUS.md).

Executable gate: `python madrix/verify_results_snapshot.py` checks active h5ad dimensions, h5ad obs/var/obsm/uns schemas, direct dataset metadata counts, Tahoe dose metadata, 30-driver mutation feature panels, active CSV table schemas and row counts, headline metric recomputation, `MANUSCRIPT_ASSETS_MANIFEST.json` quantitative claims and file references, main figure/caption order, binary PDF/PNG/TIFF export headers and file sizes, supplementary graphical export order, supplementary/report artifact references, the active E1/E2/E3 exploration export set, markdown relative links, referenced Python script paths, legacy/stale-reference context markers, manuscript text claim tables/figure numbering, Tahoe/Maynard report-level claim tables, current project/audit status docs, the Fig 1 plotting source, and absence of retired smoke/legacy/cache artifacts. `build_manuscript_assets.py` runs this gate by default after writing the manuscript asset manifest; use `--skip-result-verification` only for partial/debug builds.

## Exploration figures

- Active folder: `datasets/exploration/primary/`.
- Rebuild command: `python madrix/build_data_exploration_figures.py`.
- `dataset_summary.csv` is regenerated from the active h5ad files during the exploration build (lives in `datasets/exploration/`).
- The result snapshot verifier checks `dataset_summary.csv` values and the six primary E1/E2/E3 PDF/PNG/TIFF/caption bundles under `primary/`.
- Verified primary stems: E1 mutation oncoprint; E2 sci-Plex/Tahoe MOA bars; E3 joint response mutation UMAP; E3b mutation-context expression UMAP.
- E2 MOA panels exclude missing/unclear annotations and aggregate `Other*` MOA labels before selecting the top plotted categories.
- Removed from the active tree: supporting E3 UMAP variants, `fig_E2_drug_characterization.*`, `fig_E3_expression_umap.*`, and the old `datasets/exploration/panels/` exports.

## Headline metrics

| Claim | Verified value | Source and filter |
|---|---:|---|
| sci-Plex active h5ad dimensions | 243,373 cells x 5,000 HVG | `datasets/sciplex3_a549_cpa.h5ad` |
| Tahoe active h5ad dimensions | 40,707 cells x 5,000 HVG | `datasets/tahoe_lung_full.h5ad` |
| Maynard V2 active h5ad dimensions | 19,777 cells x 5,000 HVG | `datasets/tissue_maynard/maynard2020_cpa_ready_v2.h5ad` |
| Active h5ad schemas | required obs/var/obsm/uns fields present | direct h5py schema checks for sci-Plex 3, Tahoe lung full, and Maynard V2 |
| 30-driver mutation panel | KRAS/EGFR/TP53/STK11/KEAP1/.../ATM, shape n_cells x 30 | Tahoe `obsm['mutation_features']`, Maynard V2 `obsm['mutation_features']` and `obsm['mutation_features_v2']` |
| Tahoe dose metadata patched | 6 dose values; 98.7% nonzero-dose cells | `datasets/tahoe_lung_full.h5ad` `obs['dose_value']`; QC file `results/tahoe_dose_patch_qc.json` |
| sci-Plex OOD logFC R2, top-20 DEG median | 0.5599 | `results/metrics.csv`; `split == "ood"`, `n_top == 20`, median `r2_mean_lfc_deg` |
| sci-Plex metrics table integrity | 2,244 rows; train/valid/ood; n_top 10/20/50; 187 drugs | `results/metrics.csv` |
| sci-Plex OOD screen integrity | 12 10-uM OOD drugs | `results/sciplex_ood_screen.csv` |
| Givinostat OOD logFC R2 at 10 uM | 0.8617 | `results/metrics.csv`; `drug == "Givinostat (ITF2357)"`, `dose == 10000`, `n_top == 20` |
| Pracinostat OOD logFC R2 at 10 uM | 0.9630 | `results/metrics.csv`; `drug == "Pracinostat (SB939)"`, `dose == 10000`, `n_top == 20` |
| Dacinostat OOD logFC R2 at 10 uM | 0.9333 | `results/metrics.csv`; `drug == "Dacinostat (LAQ824)"`, `dose == 10000`, `n_top == 20` |
| OOD effect-magnitude Pearson r | 0.9668 | `results/sciplex_ood_screen.csv`; correlation `true_mag` vs `pred_mag` |
| Tahoe per-line positive median logFC R2 | 10/14 lines | `results/perline_ood_drug.csv`; median `r2_lfc` by line |
| Single-source off-diagonal transfer logFC R2 median | -5.4224 | `results/transfer_matrix.csv`; `src != tgt`, median `r2_lfc` |
| Tahoe per-line and transfer table integrity | 283 per-line rows; 196 transfer rows; 14 evaluable lines | `results/perline_ood_drug.csv`, `results/transfer_matrix.csv` |
| Tahoe all-target few-shot mutation win rate | 58.15% | `results/tahoe15_fewshot_cv.csv`; paired by `target_line`, `drug`, `seed`, compare mutation vs free `r2_lfc` |
| Tahoe all-target paired comparisons | 1,460 | `results/tahoe15_fewshot_cv.csv`; 2,920 model rows / 2 arms |
| Tahoe all-target median delta R2 logFC | +0.1498 | same paired table; median `mutation - free` |
| Tahoe all-target CV table integrity | 2,920 rows; 14 targets; 285 drugs; free/mutation arms; seed 0 | `results/tahoe15_fewshot_cv.csv` |
| Maynard LOPO table integrity | 7 fold summary rows; 93 state/biology validation rows | `results/tissue_maynard_lopo/lopo_cv_summary.csv`, `lopo_state_validation.csv`, `lopo_biological_gene_programs.csv` |
| Maynard V2 table integrity | 1,560 predictions; 93 observed validation rows; 21 driver-summary rows | `results/tissue_maynard_v2/*.csv` |
| LOPO pooled driver/state/class median Pearson DeltaX | 0.3732 | `results/tissue_maynard_lopo/lopo_biological_gene_programs.csv`; `validation_scope == "pooled_driver_state_class"` |
| Pooled-training V2 reference median Pearson DeltaX | 0.1597 | `results/tissue_maynard_v2/celltype_driver_observed_validation.csv`; same scope |
| Strict TH226 osimertinib Pearson DeltaX | 0.4155 | `results/tissue_maynard_lopo/fold_TH226/observed_validation.csv`; `validation_scope == "strict_patient_state_drug"` |
| EMT program pred-observed correlation, driver-matched | 0.8247 | `results/tissue_maynard_lopo/lopo_biological_gene_programs.csv`; `driver_matched_drug == True`, corr `pred_prog_EMT` vs `obs_prog_EMT` |
| TH248 Respiration state best Pearson | 0.5342 | `results/tissue_maynard_lopo/lopo_state_validation.csv`; max state/drug row for TH248 Respiration |

Maynard state/program reports were rebuilt from the current LOPO fold predictions and `deltaX.npz` files using the same strict patient/drug and pooled driver/state/class treatment masks as the canonical fold validation CSVs.

The executable verifier also checks the human-facing Tahoe and Maynard dashboard reports (`TAHOE_15LINE_CV_REPORT.md`, `TAHOE_15LINE_PERFORMANCE_REPORT.md`, `TAHOE_RESULTS_PACK.md`, LOPO CV/state/biology reports, and `TISSUE_MAYNARD_V2_VALIDATION_REPORT.md`) for their canonical current values. The V2 observed-validation report is generated from `pearson_delta`, `cosine_delta`, top-100 overlap, and TX-cell support columns rather than older removed rank/program-delta columns, preventing blank validation tables.

## Cleaned expired artifacts

- Removed generated Maynard smoke result folders: `results/tissue_maynard_smoke*` and `results/tissue_maynard_v2_smoke/`.
- Removed the generated V2 smoke MolFormer cache, dev smoke figure export (`maynard_tissue_v2_celltype_driver_smoke.*`), Tahoe rich-smoke CSV, and ignored LOPO smoke log.
- Removed generated Python bytecode cache directories (`__pycache__/`, `*.pyc`) from the working tree after verification runs; these are already covered by the repo's Python ignore rules.
- Executable cleanup check now asserts the retired `datasets/expr_features/` exploration folder, smoke folders/files, old exploration exports, `.DS_Store`, `__pycache__/`, and `*.pyc` artifacts are absent from the active project/documentation/result surfaces.
- Kept intentional legacy notebook exports under `results/figures/supplementary/` for supplementary S1 and sci-Plex deep dives; removed Phase-2/2b pilot CSVs, V1 tissue results, and superseded Phase-2 figures during 2026-07-08 cleanup (see `LEGACY_INDEX.md`).
- Added `.gitignore` rules to keep future smoke outputs out of the active result tree.
- Path audit: Markdown links resolve, active backticked result/data paths resolve, and the only missing backticked paths are intentional removal-ledger entries (`datasets/expr_features/`, `datasets/exploration/panels/`, and Maynard smoke outputs).
- Executable path audit now checks 91 relative markdown links and 33 referenced `madrix/*.py` script/config paths.
- Legacy/tutorial notebooks that mention `datasets/expr_features/`, `datasets/tahoe_lung_subset_sub.h5ad`, sci-Plex 2, combo-sciplex, or LINCS now carry top-level status notes that mark them as historical candidate audits rather than active IMPACT manuscript workflows.
- Executable stale-reference context check now scans 7 markdown/notebook files containing retired Tahoe-subset, `datasets/expr_features`, or removed exploration/smoke artifact names and requires each to have a top-level status, legacy, audit, or verification marker.

## Figure bundle integrity

- Active main manuscript figure bundle: six stems in `results/figures/main/`, each with PDF/PNG/TIFF plus caption; exports are checked for binary signature and nontrivial size.
- The Maynard scRNA-seq story report and marker ledger are checked for repo-relative figure paths, cohort counts, marker genes, and panel-F prediction support.
- Supplementary re-export bundle: six stems in `results/figures/supplementary/`, each with PDF/PNG/TIFF checked for binary signature and nontrivial size.
- `CELL_CAPTIONS_MANIFEST.json`, `CELL_FIGURES_MANIFEST.md`, and `MANUSCRIPT_ASSETS_MANIFEST.json` now enumerate only active main manuscript figures in manuscript order.
- `MANUSCRIPT_ASSETS_MANIFEST.json` key CSV and manuscript-text references are checked for both order and existence.
- Caption and manuscript-text numbering are aligned to six main figures: Fig. 4 cohort, Fig. 5 LOPO tissue validation, and Fig. 6 tissue biological interpretation.
- Manuscript-facing key-claim tables, main captions, current status/tutorial/roadmap docs, the fifteen-line Tahoe plan/performance report, supplementary sci-Plex legacy captions, and Fig 1 source now carry exact verifier values (`0.5599`, `0.9668`, `0.9630`, `0.9333`, `0.8617`, `0.1498`, `0.3732`, `0.1597`, `0.4155`, `0.8247`, `0.5342`) rather than only rounded prose values or retired figure-bundle names.
- Single-source transfer failure (off-diagonal logFC R² median `-5.4224`) is documented in supplementary materials and scope boundaries, not as the main Figure 3 claim.
- Supplementary materials are separated into six graphical Cell-width re-exports plus legacy/table/report supplements S1 and S6-S8; `SUPPLEMENTARY_FIGURES_MANIFEST.md` and `SUPPLEMENTARY_FIGURES_CELL.md` use the same supplement order, and all 29 concrete supplementary artifact references are checked for existence.
- Standalone `build_cell_figures.py` writes its manifest into the requested output directory and handles custom absolute `--outdir` paths.

## Superseded numbers

- Canonical Tahoe headline: all-target CV, 14 evaluable targets, 2,920 model-condition rows, 1,460 paired target-drug comparisons, 58.2% mutation win rate. Four-target pilot CSV and Phase-2b held-out-line CSV were removed 2026-07-08.

## Verification commands

```bash
python madrix/verify_results_snapshot.py
python madrix/build_data_exploration_figures.py
python madrix/build_cell_figure_captions.py
python madrix/build_maynard_lopo_analysis.py
python madrix/build_maynard_lopo_state_validation.py
python madrix/build_maynard_lopo_biological_insights.py
python madrix/build_tissue_v2_validation_report.py
python madrix/build_manuscript_assets.py --skip-validation --skip-figures --skip-captions --skip-supplementary
python madrix/build_cell_figures.py --skip-tahoe-cv --skip-maynard-v2 --skip-maynard-story --skip-maynard-lopo --skip-fig1 --skip-sciplex
python -m py_compile \
  madrix/verify_results_snapshot.py \
  madrix/build_manuscript_assets.py \
  madrix/build_cell_figures.py \
  madrix/build_data_exploration_figures.py \
  madrix/build_tissue_v2_validation_report.py \
  madrix/plot_fig1_architecture.py \
  madrix/plot_E1_mutation_status.py \
  madrix/plot_E2_drug_functions.py \
  madrix/plot_E3_expression_cells.py \
  madrix/plot_E3_response_umap.py \
  madrix/build_cell_figure_captions.py \
  madrix/plot_tahoe15_cv_figures.py \
  madrix/build_tahoe15_cv_report.py \
  madrix/build_maynard_lopo_analysis.py \
  madrix/build_maynard_lopo_state_validation.py \
  madrix/build_maynard_lopo_biological_insights.py
```
