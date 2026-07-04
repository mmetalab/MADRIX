# Figure 3 — Tahoe-15 cross-line mutation-aware transfer

**Files:** `tahoe15_cv_figure.pdf` / `.png` / `.tiff`
**Order:** Figure 3 of 5
**Dataset:** Tahoe lung, 15 lines (14 evaluable targets) · **Model:** mutation-aware chemCPA

## Caption
**Genotype-conditioned cross-line transfer on Tahoe lung cell lines.**
(**A**) Single-source transfer matrix (14×14): off-diagonal logFC R² near zero — drug effects do not transfer by genotype similarity alone.
(**B**) Few-shot cross-validation: free line embedding vs mutation-aware conditioning across 2,920 target–drug pairs (28 model pairs).
(**C**) Per-target-line mutation win rate (mutation beats free embedding).
(**D**) Mutation win fraction stratified by true effect size (|logFC|); gains concentrate on strong-effect conditions.

## Key results
- Mutation-aware conditioning wins **58.2%** of paired conditions (median Δ R²_logFC = 0.15).
- Per-line OOD training: 10/14 lines positive median logFC R² when the target line is observed.

## Provenance
`cpa_training/plot_tahoe15_cv_figures.py`; `cpa_training/results/tahoe15_fewshot_cv.csv`, `transfer_matrix.csv`, `perline_ood_drug.csv`.
