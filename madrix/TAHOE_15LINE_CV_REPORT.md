# Tahoe-15 all-target few-shot CV report

## Status

- Status: **complete**.
- Result source: `madrix/results/tahoe15_fewshot_cv.csv` (all-target CV).
- Expected evaluable target lines: 14.
- Completed target lines in CSV: 14.
- Completed model arms in CSV: free, mutation.
- Rows: 2,920.
- Evaluable target rule: at least 5 DMSO/control cells and at least one drug condition with at least 5 cells.
- Note: the current Tahoe-15 h5ad contains NCI-H460, but it is excluded from CV because it lacks enough controls.
- Dose note: the active Tahoe h5ad contains parsed `dose_value`/`log_dose` from sample metadata; this report's headline comparisons remain paired by target line and drug.

## How to run

```bash
python madrix/run_tahoe15_fewshot_cv.py \
  --targets all \
  --modes free,mutation \
  --epochs 80 \
  --batch-size 512

python madrix/build_tahoe15_cv_report.py
```

## Overall model summary

| Model | Targets | Conditions | Median R2 mean | Median R2 logFC | Median Pearson logFC | Median true abs logFC | Median train min |
| --- | --- | --- | --- | --- | --- | --- | --- |
| free | 14 | 1460 | 0.749 | -2.261 | 0.569 | 0.244 | 27.640 |
| mutation | 14 | 1460 | 0.766 | -2.012 | 0.483 | 0.244 | 27.889 |

## Mutation-aware benefit

- Paired target-drug conditions: 1,460.
- Median delta R2 logFC (mutation - free): 0.150.
- Fraction of paired conditions where mutation > free: 0.582.

| Target line | Paired conditions | Free R2 logFC | Mutation R2 logFC | Delta | Free R2 mean | Mutation R2 mean | Mutation win frac |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A549 | 94 | -2.653 | -0.654 | 1.999 | 0.697 | 0.850 | 0.979 |
| SHP-77 | 92 | -2.968 | -1.773 | 1.195 | 0.562 | 0.673 | 0.902 |
| NCI-H2030 | 92 | -1.444 | -1.132 | 0.312 | 0.842 | 0.819 | 0.641 |
| NCI-H596 | 19 | -3.588 | -3.304 | 0.284 | 0.880 | 0.880 | 0.632 |
| NCI-H661 | 263 | -3.431 | -3.148 | 0.283 | 0.795 | 0.797 | 0.654 |
| HOP62 | 93 | -1.626 | -1.352 | 0.274 | 0.853 | 0.868 | 0.613 |
| A-427 | 93 | -2.588 | -2.363 | 0.225 | 0.872 | 0.880 | 0.548 |
| NCI-H2122 | 63 | -3.384 | -3.167 | 0.216 | 0.643 | 0.671 | 0.587 |
| NCI-H1573 | 94 | -0.807 | -0.687 | 0.120 | 0.500 | 0.573 | 0.691 |
| NCI-H1792 | 94 | -2.036 | -1.931 | 0.105 | 0.909 | 0.920 | 0.660 |
| NCI-H2347 | 94 | -1.396 | -1.373 | 0.023 | 0.655 | 0.688 | 0.596 |
| SW 900 | 94 | -1.934 | -2.117 | -0.183 | 0.754 | 0.711 | 0.309 |
| SW 1271 | 181 | -3.954 | -4.202 | -0.247 | 0.831 | 0.770 | 0.343 |
| NCI-H23 | 94 | -1.050 | -1.902 | -0.852 | 0.440 | 0.263 | 0.128 |

## Missing target/model pairs

_No rows._

## Interpretation checkpoint

Use this report as the canonical Tahoe-15 CV dashboard. The key paper claim should be based on paired target-drug comparisons: whether `MutationEmbedding` improves held-out target-line drug effects relative to a free cell-line embedding when only target controls are observed.
