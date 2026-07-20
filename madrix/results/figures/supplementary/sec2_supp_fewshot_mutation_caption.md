# Figure M2 — few-shot free vs mutation-aware embedding

**Dataset:** Tahoe-100M lung subset (`tahoe_lung_full.h5ad`). **Design (few-shot, all-target CV):** one chemCPA trained per target line with that line's DMSO controls in the training split and held-out drug cells in the evaluation split; 14 evaluable targets, 285 drugs, free vs `MutationEmbedding` arms. Results: `results/tahoe15_fewshot_cv.csv` (canonical; 2,920 model rows, 1,460 paired comparisons).

## Panels

- **A** Median R²(logFC) per target line: free line embedding (blue) vs mutation-aware embedding (orange).

## Headline

Mutation-aware wins **58.2%** of paired target-drug comparisons; median ΔR²(logFC) = **+0.1498**.

## Workflow

`madrix/run_tahoe15_fewshot_cv.py` → `madrix/plot_supplementary_figures.py` (Cell-width re-export). Nature rcParams (Arial, 300-dpi PNG + PDF `fonttype=42`).
