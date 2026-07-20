# chemCPA lung cancer — final project report

**Mutation-aware compositional perturbation autoencoder for lung cancer drug response prediction across cell lines and patient tumor scRNA-seq.**

> **Start here for honest status and limitations:** [`PROJECT_STATUS.md`](PROJECT_STATUS.md) · Progress log: [`PROJECT_LOG.md`](PROJECT_LOG.md) · Removed artifacts: [`LEGACY_INDEX.md`](LEGACY_INDEX.md)

Last audit: 2026-07-07 · Reproducibility: `python madrix/build_manuscript_assets.py`

---

## Executive summary

We built and evaluated a mutation-aware extension of chemCPA on three data axes:

1. **sci-Plex 3 A549** — chemical / unseen-drug generalization (MoLFormer embeddings)
2. **Tahoe-15 lung lines** — per-line OOD models and few-shot mutation embedding
3. **Maynard 2020 tumor scRNA-seq** — patient tissue application with leave-one-patient-out (LOPO) validation

**Headline findings**

| Result | Value |
|--------|-------|
| sci-Plex OOD logFC R² (median, top-20 DEG) | **+0.5599** |
| OOD effect-magnitude Pearson r (12 held-out drugs) | **0.9668** |
| Pracinostat OOD logFC R² @ 10 µM | **0.9630** |
| Dacinostat OOD logFC R² @ 10 µM | **0.9333** |
| Givinostat OOD logFC R² @ 10 µM | **0.8617** |
| Tahoe few-shot mutation win rate (1,460 paired comparisons; 2,920 model rows) | **58.2%** |
| LOPO pooled Pearson ΔX (driver/state/class) | **0.3732** (vs 0.1597 pooled training) |
| LOPO strict TH226 osimertinib Pearson ΔX | **0.4155** |
| EMT program pred–obs correlation (LOPO) | **0.8247** |
| TH248 Respiration best Pearson ΔX | **0.5342** |

The chemical axis generalizes to unseen drugs with strong effect ranking (OOD HDAC class). Per-line held-out-drug models work on Tahoe; few-shot mutation conditioning helps on the target line. Tissue validation is biologically interpretable at the program level under LOPO, though per-cell ground truth is not expected.

---

## Figure gallery (main manuscript)

All Cell-width exports: `madrix/results/figures/main/`

### Figure 1 — Model and data overview

![Figure 1](results/figures/main/sec0_architecture.png)

Three training axes (sci-Plex, Tahoe, Maynard), chemCPA module graph, and evaluation regimes mapped to Figures 2–6.

### Figure 2 — sci-Plex unseen-drug generalization

![Figure 2](results/figures/main/sec1_sciplex_chemistry.png)

Median OOD logFC R² **0.5599**; OOD HDAC exemplars Pracinostat (**0.9630**), Dacinostat (**0.9333**), Givinostat (**0.8617**); real OOD effect screen **r = 0.9668** from `results/sciplex_ood_screen.csv`.

### Figure 3 — Tahoe per-line and few-shot genotype conditioning

![Figure 3](results/figures/main/sec2_tahoe_genotype.png)

Per-line OOD medians (**10/14** positive; A549 **0.674**); mutation embedding wins **58.2%** of 1,460 paired few-shot target-drug comparisons.

### Figure 4 — Patient tumor scRNA-seq cohort

![Figure 4](results/figures/main/sec3a_maynard_cohort.png)

Seven patients, driver/state annotation, malignant-state support, and marker programs for the tissue application.

### Figure 5 — Patient LOPO tissue validation

![Figure 5](results/figures/main/sec3b_maynard_lopo.png)

LOPO validation with state heatmap, program concordance, and TH226 gene concordance.

### Figure 6 — Biological interpretation (driver × state)

![Figure 6](results/figures/main/sec3c_maynard_driver.png)

Driver-matched drug programs, TN malignant support, observed TX alignment.

---

## Supplementary materials

Cell-width graphical re-exports: `madrix/results/figures/supplementary/`

| Figure | File | Content |
|--------|------|---------|
| S2 | `sec2_supp_perline` | Per-line OOD-drug (14 lines) |
| S3 | `sec2_supp_transfer_matrix` | 14×14 transfer heatmaps |
| S4 | `sec2_supp_fewshot_mutation` | Few-shot free vs mutation |
| S5a | `sec1_supp_eval_accuracy` | sci-Plex split boxplots |
| S5b | `sec1_supp_leaderboard` | Lung-relevant drug ranking |
| S5c | `sec1_supp_ood_screen` | OOD effect screen + per-drug R² |

S1 and S6-S8 are legacy/table/report supplements listed in `SUPPLEMENTARY_FIGURES_CELL.md`. Legacy notebook originals (pre-Cell sizing): `results/figures/supplementary/`.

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
3. Only 15/27 Tahoe lung lines materialized. The active Tahoe h5ad now carries parsed sample-metadata doses, but several legacy Tahoe result tables collapse interpretation to drug-level effects rather than a dose-response axis.
4. Alectinib/lorlatinib not in training vocabulary — ALK validation uses class-matched TKIs.
5. TH226: epithelial shutdown captured but not squamous keratin shift; TH238 has no on-treatment TX.
6. MoLFormer vs Morgan ablation deferred.

---

## Key result files

| File | Description |
|------|-------------|
| `results/metrics.csv` | sci-Plex per-condition R² |
| `results/sciplex_ood_screen.csv` | OOD effect magnitude (12 drugs, r=0.9668) |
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
python madrix/build_manuscript_assets.py

# OOD screen only (requires ~2 min model predict; run once or when checkpoint changes)
python madrix/build_sciplex_ood_screen.py

# Main figures only
python madrix/build_cell_figures.py
```

---

## Related documents

- **Authoritative status (goals, limitations, next steps):** [`PROJECT_STATUS.md`](PROJECT_STATUS.md)
- **Superseded artifacts and retired numbers:** [`LEGACY_INDEX.md`](LEGACY_INDEX.md)
- **Final project report (figures + summary):** [`PROJECT_REPORT.md`](PROJECT_REPORT.md)
- Manuscript results draft: [`MANUSCRIPT_RESULTS_DRAFT.md`](MANUSCRIPT_RESULTS_DRAFT.md)
- Six-figure map: [`RESULTS_SECTIONS_CELL.md`](RESULTS_SECTIONS_CELL.md)
- Supplementary index: [`SUPPLEMENTARY_FIGURES_CELL.md`](SUPPLEMENTARY_FIGURES_CELL.md)
- Figure index: [`results/figures/RESULTS_INDEX.md`](results/figures/RESULTS_INDEX.md)
- Asset manifest: [`MANUSCRIPT_ASSETS_MANIFEST.json`](MANUSCRIPT_ASSETS_MANIFEST.json)
- LOPO report: [`results/tissue_maynard_lopo/MAYNARD_LOPO_CV_REPORT.md`](results/tissue_maynard_lopo/MAYNARD_LOPO_CV_REPORT.md)
- Tahoe CV report: [`TAHOE_15LINE_CV_REPORT.md`](TAHOE_15LINE_CV_REPORT.md)

---

## Conclusion

The project delivers a coherent lung-cancer drug-response modeling package: benchmark-level unseen-drug generalization on sci-Plex, relative few-shot mutation benefit on Tahoe-15 (58.2% win rate; zero-shot transfer fails), and biologically grounded tissue validation under patient holdout at the program level. The figure bundle, CSV artifacts, and build scripts are complete and verified; scientific limitations (weak cross-line magnitude, 15/27 lines, post-hoc `MutationEmbedding`, disentanglement) are documented in [`PROJECT_STATUS.md`](PROJECT_STATUS.md). Deferred items (Morgan ablation, clinical TKI panel expansion, Tahoe-27) are listed there as future work.
