# chemCPA lung cancer — final project report

**Mutation-aware compositional perturbation autoencoder for lung cancer drug response prediction across cell lines and patient tumor scRNA-seq.**

Build date: 2026-07-04 · Reproducibility: `python cpa_training/build_manuscript_assets.py`

---

## Executive summary

We built and evaluated a mutation-aware extension of chemCPA on three data axes:

1. **sci-Plex 3 A549** — chemical / unseen-drug generalization (MoLFormer embeddings)
2. **Tahoe-15 lung lines** — cross-line transfer with mutation embeddings
3. **Maynard 2020 tumor scRNA-seq** — patient tissue application with leave-one-patient-out (LOPO) validation

**Headline findings**

| Result | Value |
|--------|-------|
| sci-Plex OOD logFC R² (median, top-20 DEG) | **+0.56** |
| OOD effect-magnitude Pearson r (12 held-out drugs) | **0.97** |
| Givinostat OOD logFC R² @ 10 µM | **0.86** |
| Trametinib OOD logFC R² @ 10 µM | **−0.28** |
| Tahoe few-shot mutation win rate (2,920 pairs) | **58.2%** |
| LOPO pooled Pearson ΔX (driver/state/class) | **0.37** (vs 0.16 pooled training) |
| LOPO strict TH226 osimertinib Pearson ΔX | **0.42** |
| EMT program pred–obs correlation (LOPO) | **0.83** |

The chemical axis generalizes to unseen drugs with strong effect ranking. Cross-line transfer fails in zero-shot but improves with few-shot mutation conditioning. Tissue validation is biologically interpretable at the program level under LOPO, though per-cell ground truth is not expected.

---

## Figure gallery (main manuscript)

All Cell-width exports: `cpa_training/results/figures/cell/`

### Figure 1 — Model and data overview

![Figure 1](results/figures/cell/fig1_architecture.png)

Three training axes (sci-Plex, Tahoe, Maynard), chemCPA module graph, and evaluation regimes mapped to Figures 2–5.

### Figure 2 — sci-Plex unseen-drug generalization

![Figure 2](results/figures/cell/sciplex_cell_figure.png)

Median OOD logFC R² ≈ +0.56; reconstruction R² ≈ 0.98; Givinostat strong / Trametinib weak; real OOD effect screen **r = 0.97** from `results/sciplex_ood_screen.csv`.

### Figure 3 — Tahoe cross-line mutation-aware CV

![Figure 3](results/figures/cell/tahoe15_cv_figure.png)

Transfer matrix failure off-diagonal; mutation embedding wins **58.2%** of few-shot pairs; effect-size-stratified wins.

### Figure 4 — Patient tumor application (cohort + LOPO)

![Figure 4a](results/figures/cell/maynard_scrna_story.png)

![Figure 4b](results/figures/cell/maynard_lopo_tissue_validation.png)

Seven patients, driver/state annotation; LOPO validation with state heatmap, program concordance, TH226 gene concordance.

### Figure 5 — Biological interpretation (driver × state)

![Figure 5](results/figures/cell/maynard_tissue_v2_celltype_driver.png)

Driver-matched drug programs, TN malignant support, observed TX alignment.

---

## Supplementary figures

Cell-width re-exports: `cpa_training/results/figures/supplementary/`

| Figure | File | Content |
|--------|------|---------|
| S2 | `fig_tahoe_T3_perline` | Per-line OOD-drug (14 lines) |
| S3 | `fig_M1_transfer_matrix` | 14×14 transfer heatmaps |
| S4 | `fig_M2_fewshot_mutation` | Few-shot free vs mutation |
| S5a | `fig2_eval_accuracy` | sci-Plex split boxplots |
| S5b | `fig_cs1_leaderboard` | Lung-relevant drug ranking |
| S5c | `fig_cs4_counterfactual` | OOD effect screen + per-drug R² |

Legacy notebook originals (pre-Cell sizing): `results/figures/legacy/`

---

## Methods summary

- **Model:** chemCPA with NB decoder, MoLFormer 768-d drug embeddings, `MutationEmbedding` for genotype/context
- **sci-Plex training:** converged Phase-C checkpoint `lightning_logs/sciplex3_a549_molformer`
- **Tahoe CV:** `run_tahoe15_fewshot_cv.py` — 14 targets, free vs mutation, 2,920 rows
- **Tissue LOPO:** `run_maynard_tissue_lopo_cv.py` — 7 patients, 50 epochs/fold
- **Figures:** `build_cell_figures.py`, `build_supplementary_figures.py`, `cell_figure_style.py`

---

## Limitations

1. Aggregate logFC *means* are negative on weak-effect conditions — report **medians** and stratify by effect size.
2. Zero-shot cross-line transfer fails; few-shot with target-line controls is the tractable regime.
3. Only 15/27 Tahoe lung lines materialized; dose axis constant on Tahoe in canonical runs.
4. Alectinib/lorlatinib not in training vocabulary — ALK validation uses class-matched TKIs.
5. TH226: epithelial shutdown captured but not squamous keratin shift; TH238 has no on-treatment TX.
6. MoLFormer vs Morgan ablation deferred.

---

## Key result files

| File | Description |
|------|-------------|
| `results/metrics.csv` | sci-Plex per-condition R² |
| `results/sciplex_ood_screen.csv` | OOD effect magnitude (12 drugs, r=0.967) |
| `results/tahoe15_fewshot_cv.csv` | All-target few-shot CV |
| `results/transfer_matrix.csv` | Single-source transfer matrix |
| `results/perline_ood_drug.csv` | Per-line OOD metrics |
| `results/tissue_maynard_lopo/lopo_cv_summary.csv` | LOPO fold summary |
| `results/tissue_maynard_lopo/lopo_state_validation.csv` | State-stratified validation |
| `results/tissue_maynard_lopo/lopo_biological_gene_programs.csv` | Program concordance |

---

## Rebuild commands

```bash
# Full manuscript package (figures + captions + manifest)
python cpa_training/build_manuscript_assets.py

# OOD screen only (requires ~2 min model predict; run once or when checkpoint changes)
python cpa_training/build_sciplex_ood_screen.py

# Main figures only
python cpa_training/build_cell_figures.py
```

---

## Related documents

- **Final project report (figures + summary):** [`PROJECT_REPORT.md`](PROJECT_REPORT.md)
- Manuscript results draft: [`MANUSCRIPT_RESULTS_DRAFT.md`](MANUSCRIPT_RESULTS_DRAFT.md)
- Five-figure map: [`RESULTS_SECTIONS_CELL.md`](RESULTS_SECTIONS_CELL.md)
- Supplementary index: [`SUPPLEMENTARY_FIGURES_CELL.md`](SUPPLEMENTARY_FIGURES_CELL.md)
- Figure index: [`results/figures/RESULTS_INDEX.md`](results/figures/RESULTS_INDEX.md)
- Asset manifest: [`MANUSCRIPT_ASSETS_MANIFEST.json`](MANUSCRIPT_ASSETS_MANIFEST.json)
- LOPO report: [`results/tissue_maynard_lopo/MAYNARD_LOPO_CV_REPORT.md`](results/tissue_maynard_lopo/MAYNARD_LOPO_CV_REPORT.md)
- Tahoe CV report: [`TAHOE_15LINE_CV_REPORT.md`](TAHOE_15LINE_CV_REPORT.md)

---

## Conclusion

The project delivers a coherent lung-cancer drug-response modeling package: benchmark-level unseen-drug generalization on sci-Plex, line-specific few-shot mutation benefit on Tahoe-15, and biologically grounded tissue validation under patient holdout. The figure set, CSV artifacts, and build scripts are manuscript-ready; deferred items (Morgan ablation, clinical TKI panel expansion, Tahoe-27) are documented as future work.
