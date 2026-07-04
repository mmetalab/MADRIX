# Supplementary figures — Cell manuscript

Mapping of supplementary figures (S1–S8) to existing artifacts. No new experiments required for v1 manuscript package.

| Fig | Topic | Primary file(s) | Caption source |
|-----|-------|-----------------|----------------|
| **S1** | Tahoe-15 composition, doses, mutation features | `results/figures/fig_tahoe_T1_overview.pdf` | `fig_tahoe_T1_overview_caption.md` |
| **S2** | Full per-line OOD-drug metrics (14 lines) | `results/perline_ood_drug.csv` | `TAHOE_15LINE_PERFORMANCE_REPORT.md` |
| **S3** | Single-source transfer matrix + summaries | `results/figures/fig_M1_transfer_matrix.pdf`, `results/transfer_matrix.csv` | `fig_M1_transfer_matrix_caption.md` |
| **S4** | Few-shot CV robustness (14 targets, 2,920 rows) | `results/tahoe15_fewshot_cv.csv`, `results/figures/cell/tahoe15_cv_figure.pdf` | `tahoe15_cv_figure_caption.md` |
| **S5** | Additional sci-Plex OOD case studies | `fig_cs1_leaderboard`, `fig_cs2_givinostat_hdac`, `fig_cs3_trametinib_kras`, `fig_cs4_counterfactual` | `fig_cs*_caption.md` |
| **S6** | Maynard QC, annotation, gene overlap | `results/tissue_maynard_v2/maynard_v2_annotation_qc.json`, `sciplex3_tahoe5000_qc.json` | `TISSUE_MAYNARD_DATA_REPORT.md` |
| **S7** | LOPO biological gene/program table | `results/tissue_maynard_lopo/lopo_biological_gene_programs.csv` | `MAYNARD_LOPO_BIOLOGICAL_INSIGHTS.md` |
| **S8** | State-stratified LOPO validation | `results/tissue_maynard_lopo/lopo_state_validation.csv` | `MAYNARD_LOPO_STATE_VALIDATION.md` |

## Build commands

```bash
python cpa_training/build_manuscript_assets.py
```

## Deferred supplementary content (post-manuscript)

- **S9 (future):** MoLFormer vs Morgan fingerprint ablation on sci-Plex OOD split
- **S10 (future):** Hallmark GSEA on LOPO shared gene sets
- **S11 (future):** Expanded tissue drug panel with explicit alectinib/lorlatinib SMILES

## Related main figures

Main figures 1–5 are exported to `results/figures/cell/` with captions via `build_cell_figure_captions.py`. See `RESULTS_SECTIONS_CELL.md` and `MANUSCRIPT_RESULTS_DRAFT.md`.
