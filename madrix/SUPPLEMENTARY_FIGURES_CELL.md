# Supplementary materials — Cell manuscript

**Status note (2026-07-08).** Historical mapping of supplementary materials S1–S8. Retired stems are listed at the bottom for audit only.

Mapping of supplementary materials (S1–S8) to existing artifacts. Eleven graphical supplements are Cell-width re-exports in `results/figures/supplementary/` with section-prefixed stems; S6–S8 are table/report supplements cited from the files below.

| Fig | Topic | Primary file(s) | Caption source |
|-----|-------|-----------------|----------------|
| **S1** | Tahoe-15 composition, doses, mutation features | `datasets/exploration/dataset_summary.csv`, `datasets/exploration/primary/fig_E1_mutation_oncoprint.pdf` | `datasets/exploration/primary/fig_E1_mutation_oncoprint_caption.md` |
| **S2** | Full per-line OOD-drug metrics (14 lines) | `results/perline_ood_drug.csv`, `results/figures/supplementary/sec2_supp_perline.pdf`, `results/figures/supplementary/sec2_supp_latent_umap.pdf` | `results/figures/supplementary/sec2_supp_perline_caption.md`, `results/figures/supplementary/sec2_supp_latent_umap_caption.md`, `TAHOE_15LINE_PERFORMANCE_REPORT.md` |
| **S3** | Single-source transfer matrix + summaries | `results/figures/supplementary/sec2_supp_transfer_matrix.pdf`, `results/transfer_matrix.csv` | `results/figures/supplementary/sec2_supp_transfer_matrix_caption.md` |
| **S4** | Few-shot CV robustness (14 targets, 2,920 rows) | `results/tahoe15_fewshot_cv.csv`, `results/figures/supplementary/sec2_supp_fewshot_mutation.pdf` | `results/figures/supplementary/sec2_supp_fewshot_mutation_caption.md` |
| **S5** | Additional sci-Plex OOD case studies | `results/figures/supplementary/sec1_supp_eval_accuracy.pdf`, `results/figures/supplementary/sec1_supp_leaderboard.pdf`, `results/figures/supplementary/sec1_supp_ood_screen.pdf`, `results/figures/supplementary/sec1_supp_split_benchmark.pdf`, `results/figures/supplementary/sec1_supp_effect_size.pdf`, `results/figures/supplementary/sec1_supp_pathway_enrichment.pdf`, `results/figures/supplementary/sec1_supp_representation_ablation.pdf` | `results/figures/supplementary/sec1_supp_eval_accuracy_caption.md`, `results/figures/supplementary/sec1_supp_leaderboard_caption.md`, `results/figures/supplementary/sec1_supp_ood_screen_caption.md`, `results/figures/supplementary/sec1_supp_split_benchmark_caption.md`, `results/figures/supplementary/sec1_supp_effect_size_caption.md`, `results/figures/supplementary/sec1_supp_pathway_enrichment_caption.md`, `results/figures/supplementary/sec1_supp_representation_ablation_caption.md` |
| **S6** | Maynard QC, annotation, gene overlap | `results/tissue_maynard_v2/maynard_v2_annotation_qc.json`, `results/tissue_maynard_v2/sciplex3_tahoe5000_qc.json` | `TISSUE_MAYNARD_DATA_REPORT.md` |
| **S7** | LOPO biological gene/program table | `results/tissue_maynard_lopo/lopo_biological_gene_programs.csv` | `results/tissue_maynard_lopo/MAYNARD_LOPO_BIOLOGICAL_INSIGHTS.md` |
| **S8** | State-stratified LOPO validation | `results/tissue_maynard_lopo/lopo_state_validation.csv` | `results/tissue_maynard_lopo/MAYNARD_LOPO_STATE_VALIDATION.md` |

## Build commands

```bash
python madrix/build_manuscript_assets.py
python madrix/build_supplementary_figures.py
python madrix/reorganize_figure_exports.py
```

## Deferred supplementary content (post-manuscript)

- **S9:** MoLFormer vs Morgan fingerprint ablation — `sec1_supp_representation_ablation` (build after `run_sciplex_morgan_ablation.py`)
- **S10:** Hallmark ORA on Givinostat OOD genes — `sec1_supp_pathway_enrichment`
- **S11 (future):** Expanded tissue drug panel with explicit alectinib/lorlatinib SMILES

## Related main figures

Main figures 1–6 are exported to `results/figures/main/` with captions via `build_cell_figure_captions.py`. See `RESULTS_SECTIONS_CELL.md` and `MANUSCRIPT_RESULTS_DRAFT.md`.

## Retired supplements (removed 2026-07-08; historical ledger)

Legacy notebook exports and out-of-story figures removed during figure reorganization. HDAC exemplar numbers remain in main `sec1_sciplex_chemistry`; transfer matrix numbers remain in `sec2_supp_transfer_matrix`. See `LEGACY_INDEX.md`.
