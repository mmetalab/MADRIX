# Figure 3 — Tahoe-15 per-line and few-shot genotype conditioning

**Files:** `sec2_tahoe_genotype.pdf` / `.png` / `.tiff`
**Section:** §2 Genotype · **Order:** Figure 3 of 6
**Dataset:** Tahoe lung, 15 lines (14 evaluable targets) · **Model:** mutation-aware chemCPA

## Caption
**Line-specific OOD-drug prediction and few-shot genotype conditioning on Tahoe lung cell lines.**
(**A**) Per-line held-out-drug models: median logFC R² by line (**10/14** positive; A549 **0.674** highlighted).
(**B**) Few-shot cross-validation: free line embedding vs mutation-aware conditioning across 2,920 model-condition rows, forming 1,460 paired target-drug comparisons from 28 target/model runs.
(**C**) Per-target-line mutation win rate (mutation beats free embedding).
(**D**) Mutation win fraction stratified by true effect size (|logFC|); gains concentrate on strong-effect conditions.

## Key results
- Mutation-aware conditioning wins **58.2%** of paired conditions (median Δ R²_logFC = 0.1498).
- Per-line OOD training: 10/14 lines positive median logFC R² when the target line is observed.
- Strongest line case studies: **A549** (per-line OOD) and **SHP-77** (few-shot mutation gain).

## Provenance
`madrix/figures/sec2_tahoe_genotype.py`; `madrix/results/tahoe15_fewshot_cv.csv`, `perline_ood_drug.csv`. Single-source transfer matrix: supplementary `sec2_supp_transfer_matrix`.
