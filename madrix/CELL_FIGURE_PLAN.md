# Cell-aligned results figure plan

> **Status note (2026-07-07).** Historical production plan. Current Cell-style exports live in `results/figures/main/`; use `results/figures/RESULTS_INDEX.md` and `MANUSCRIPT_ASSETS_MANIFEST.json` as the authoritative figure inventory.

Checked on 2026-07-02 against:

- Cell Press figure guidelines: https://www.cell.com/information-for-authors/figure-guidelines
- Cell final submission instructions: https://www.cell.com/cell/information-for-authors/final-submission

## Production checklist

- Submit each main figure as one assembled file, with all panels together on one page.
- Keep figures within a single 8.5 x 11 inch page.
- Use Cell Press two-column research widths: 85 mm, 114 mm, or 174 mm.
- Use Arial or Helvetica-like sans-serif text at about 6-8 pt at final print size.
- Use capital panel labels.
- Keep line weights in the 0.5-1.5 pt range.
- Use RGB color. Avoid red/green pairings and rainbow/jet maps.
- Export vector plots as PDF for editing and TIFF for final production.
- Use at least 300 dpi for color or grayscale, 500 dpi for black-and-white images, and 1000 dpi for line art when rasterized.
- Keep legends/captions in the manuscript, not embedded as large explanatory text in the figure.

Use `madrix/cell_figure_style.py` for shared matplotlib settings, figure widths, panel labels, and PDF/TIFF export.

## Proposed main figures

### Figure 1. Mutation-aware drug perturbation model

Purpose: show the biological and modeling problem in one clean schematic.

Panels:

- A. Data frame: sciPlex A549 for chemical generalization, Tahoe-100M/Tahoe-15 lung lines for mutation-aware transfer, lung cancer scRNA-seq for application.
- B. Model: basal expression encoder, MoLFormer drug encoder, dose module, mutation-vector MLP, CPA latent composition, NB decoder.
- C. Evaluation splits: unseen drug, seen-line held-out drug, held-out target-line few-shot, and tumor-cell application.

Status: can be built immediately as a vector schematic.

### Figure 2. Chemical generalization on sciPlex

Purpose: establish that the drug representation and CPA backbone are credible before Tahoe transfer.

Panels:

- A. A549 train/valid/OOD-drug performance summary.
- B. Mean-expression R² by split.
- C. OOD HDAC exemplars: Pracinostat, Dacinostat, Givinostat.
- D. In-silico OOD effect ranking: predicted vs observed effect magnitude.

Status: built (`sec1_sciplex_chemistry`).

### Figure 3. Tahoe-15 per-line and few-shot genotype conditioning

Purpose: show line-specific held-out-drug models work and few-shot MutationEmbedding helps on the target line.

Panels:

- A. Per-line median R2 logFC (held-out drugs), ordered by performance; 10/14 positive.
- B. All-target few-shot CV: paired free vs MutationEmbedding R2 logFC by target line.
- C. Condition-level delta mutation-minus-free by target line.
- D. Fraction of target-drug conditions where mutation beats free, stratified by effect size.

Status: built (`sec2_tahoe_genotype`). Single-source transfer matrix moved to supplementary S3.

### Figure 4. Patient tumor scRNA-seq cohort (conventional views)

Purpose: establish cohort context before tissue validation.

Panels:

- A. Cell-type UMAP (malignant vs non-malignant).
- B. Malignant cells colored by patient ID.
- C. Malignant cells colored by transcriptional state.
- D. Canonical marker dotplot.
- E. Program-score violins by malignant state.
- F. Treatment status bar (TN / TX).

Status: built (`sec3a_maynard_cohort`).

### Figure 5. Leave-one-patient-out tissue validation

Purpose: validate predicted drug responses at program and state level.

Panels:

- A. LOPO per-patient Pearson ΔX summary.
- B. EMT program pred–obs scatter (driver-matched drugs).
- C. State-stratified Pearson heatmap (TH248/TH231/TH226).
- D. TH226 osimertinib shared top-20 genes.

Status: built (`sec3b_maynard_lopo`).

### Figure 6. Driver × state biological interpretation

Purpose: connect predictions to driver-matched drug biology in malignant states.

Panels:

- A. TN malignant support by driver × state.
- B. Driver-matched vs off-target kinase response scores.
- C. Predicted gene-program heatmap by driver and drug class.
- D. Observed on-treatment alignment (strict vs pooled).

Status: built (`sec3c_maynard_driver`).

### Archived figure plan notes

The earlier split of Tahoe into separate per-line (Fig 3) and transfer-matrix (Fig 4) figures is superseded by the combined `sec2_tahoe_genotype` with per-line panel A and few-shot panels B–D. Model-centric panels previously in `sec3a_maynard_cohort` (performance bar, prediction heatmap) are demoted to Fig 6 / supplementary.

## Supplementary figures

- S1. Tahoe-15 data composition and mutation-feature matrix.
- S2. Full per-line held-out-drug metrics table and distributions.
- S3. Full transfer matrix with incoming and outgoing summaries.
- S4. All-target CV robustness: seeds, epoch sensitivity, and minimum-cell thresholds.
- S5. Additional sciPlex OOD-drug examples.
- S6. Tissue application QC, cell-type labels, malignant-cell calling, and target-gene coverage.

## Immediate build order

1. Run or resume all-target CV:

```bash
python madrix/run_tahoe15_fewshot_cv.py --targets all --modes free,mutation --epochs 80 --batch-size 512
python madrix/build_tahoe15_cv_report.py
```

2. Build Figure 4B-D directly from `results/tahoe15_fewshot_cv.csv`.
3. Rebuild Figure 3 with the same target-line order used in Figure 4.
4. Export every figure through `save_cell_figure(..., formats=("pdf", "tiff", "png"))`; use PNG only for quick review.
