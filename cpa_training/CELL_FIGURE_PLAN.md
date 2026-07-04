# Cell-aligned results figure plan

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

Use `cpa_training/cell_figure_style.py` for shared matplotlib settings, figure widths, panel labels, and PDF/TIFF export.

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
- B. OOD drug logFC examples: strong case such as Givinostat and weak case such as Trametinib.
- C. In-silico OOD effect ranking: predicted vs observed effect magnitude.
- D. Optional MoLFormer vs Morgan ablation if we run the fingerprint baseline.

Status: mostly available from existing sciPlex results.

### Figure 3. Tahoe-15 per-line perturbation performance

Purpose: report each cell line's held-out-drug performance when the line is observed during training.

Panels:

- A. Per-line median R2 mean and R2 logFC, ordered by R2 logFC.
- B. Condition-level distribution by line, with point size or alpha showing cells per condition.
- C. Performance versus true effect size.
- D. Data availability strip: controls, drug cells, and evaluable drugs per line.

Status: current per-line OOD-drug results exist; update after all-target CV if the exact split changes.

### Figure 4. Cross-line transfer and mutation-aware few-shot CV

Purpose: make the core Tahoe claim.

Panels:

- A. Single-source transfer matrix showing off-diagonal effect-transfer failure.
- B. All-target Tahoe-15 few-shot CV: paired free vs MutationEmbedding R2 logFC by target line.
- C. Delta mutation-minus-free by target line, with confidence intervals or bootstrap intervals.
- D. Fraction of target-drug conditions where mutation beats free, stratified by effect size.

Status: panel A exists. Panels B-D come from `results/tahoe15_fewshot_cv.csv`.

### Figure 5. Lung cancer scRNA-seq application

Purpose: connect the model to cell-type-specific drug response prediction in patient tumor scRNA-seq.

Panels:

- A. Workflow: tumor scRNA-seq annotation, malignant state extraction, mutation/context embedding, drug-response prediction.
- B. Predicted response by major cell type and malignant subtype/state.
- C. Drug ranking heatmap for clinically relevant agents or pathway-targeting compounds.
- D. Case-study gene program response for selected drug and cell state.

Status: requires Maynard/tissue data materialization and model application.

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
python cpa_training/run_tahoe15_fewshot_cv.py --targets all --modes free,mutation --epochs 80 --batch-size 512
python cpa_training/build_tahoe15_cv_report.py
```

2. Build Figure 4B-D directly from `results/tahoe15_fewshot_cv.csv`.
3. Rebuild Figure 3 with the same target-line order used in Figure 4.
4. Export every figure through `save_cell_figure(..., formats=("pdf", "tiff", "png"))`; use PNG only for quick review.
