# Tahoe-15 performance and transfer report

## Scope

Dataset: `datasets/tahoe_lung_full.h5ad`.

Current Tahoe modeling scope:

- 40,707 cells x 5,000 HVG.
- 15 lung cancer cell lines.
- 379 drugs.
- 516 DMSO controls.
- 30-driver mutation vector per line.

NCI-H460 is present in the h5ad but has no usable DMSO controls in the current materialization, so it is not evaluable in the per-line OOD-drug benchmark.

## 1. Per-line OOD-drug performance

Question: if a model has seen a target line, can it predict held-out drugs for that same line?

Metric: top-20 DEG R2 on mean expression and log-fold-change vs DMSO.

| Line | Held-out drug conditions | Median cells/condition | Median R2 mean | Median R2 logFC | Fraction logFC R2 > 0 |
|---|---:|---:|---:|---:|---:|
| A549 | 18 | 29.0 | 0.977 | 0.674 | 0.889 |
| NCI-H23 | 18 | 26.0 | 0.829 | 0.394 | 0.722 |
| NCI-H1573 | 18 | 26.5 | 0.869 | 0.385 | 0.833 |
| HOP62 | 18 | 28.0 | 0.925 | 0.345 | 0.722 |
| NCI-H1792 | 18 | 28.0 | 0.972 | 0.337 | 0.722 |
| NCI-H2347 | 18 | 28.5 | 0.893 | 0.322 | 0.667 |
| NCI-H2030 | 18 | 27.0 | 0.931 | 0.321 | 0.722 |
| SHP-77 | 18 | 27.0 | 0.949 | 0.219 | 0.611 |
| SW 900 | 18 | 27.5 | 0.912 | 0.034 | 0.500 |
| A-427 | 18 | 28.5 | 0.963 | 0.010 | 0.556 |
| SW 1271 | 36 | 14.0 | 0.914 | -1.480 | 0.194 |
| NCI-H661 | 52 | 10.0 | 0.894 | -1.571 | 0.135 |
| NCI-H2122 | 12 | 6.5 | 0.837 | -1.835 | 0.000 |
| NCI-H596 | 3 | 5.0 | 0.880 | -1.941 | 0.000 |

Readout:

- Reconstruction is strong across lines: median R2 mean is positive and high for every evaluable line.
- Effect prediction is line-specific: 10/14 evaluable lines have positive median logFC R2.
- A549 is the strongest current line for in-line OOD-drug prediction.
- NCI-H596, NCI-H2122, NCI-H661, and SW 1271 are the hardest current lines by logFC.

## 2. Single-source cross-line transfer

Question: can a model trained on one source line predict another target line?

Result: single-source models are line-locked.

Overall:

- Diagonal/self R2 mean median: 0.9222.
- Off-diagonal R2 mean median: 0.2360.
- Off-diagonal R2 logFC median: -5.4224.

Best incoming transfer target by median off-diagonal logFC is A549, but even its best transfer remains negative.

| Target line | Median incoming R2 mean | Median incoming R2 logFC | Best source | Best source R2 logFC |
|---|---:|---:|---|---:|
| A549 | 0.773 | -1.579 | NCI-H2122 | -0.334 |
| NCI-H2122 | 0.497 | -3.262 | SW 900 | -2.156 |
| NCI-H1573 | -0.304 | -3.589 | NCI-H596 | -0.884 |
| NCI-H596 | 0.406 | -4.083 | HOP62 | -2.962 |
| NCI-H23 | -0.447 | -4.295 | NCI-H2030 | -2.328 |
| NCI-H2347 | 0.189 | -5.178 | SW 900 | -3.024 |
| HOP62 | 0.508 | -5.346 | NCI-H2122 | -2.918 |
| NCI-H1792 | 0.804 | -5.737 | NCI-H2030 | -3.832 |
| NCI-H2030 | 0.194 | -5.992 | NCI-H1573 | -4.983 |
| SW 900 | 0.235 | -7.057 | SW 1271 | -5.938 |
| SHP-77 | -0.453 | -8.492 | NCI-H2122 | -1.617 |
| SW 1271 | 0.082 | -11.108 | NCI-H661 | -8.322 |
| A-427 | 0.159 | -17.302 | NCI-H23 | -13.043 |
| NCI-H661 | -0.594 | -17.372 | NCI-H2122 | -11.604 |

Readout:

- Cross-line mean reconstruction can be moderate for some targets.
- Cross-line effect transfer is poor for all targets.
- This motivates a shared multi-line model with target controls and mutation features, not single-source transfer.

## 3. Few-shot mutation-aware transfer

Question: if the target line contributes controls, does mutation conditioning improve held-out drug-response prediction?

Current canonical result: all 14 evaluable target lines are complete in
`TAHOE_15LINE_CV_REPORT.md` / `results/tahoe15_fewshot_cv.csv`.

- Rows: 2,920 model-condition rows (free + mutation arms).
- Paired comparisons: 1,460 target-drug pairs.
- Mutation win fraction: 58.2%.
- Median delta R2 logFC (mutation - free): +0.1498.
- Strongest gains: A549 and SHP-77; losses: NCI-H23 and SW 1271.

Earlier four-line pilot retained for historical comparison:

| Target line | Free embedding logFC R2 | Mutation logFC R2 | Delta mutation - free | Free R2 mean | Mutation R2 mean |
|---|---:|---:|---:|---:|---:|
| HOP62 | -1.810 | -1.269 | +0.541 | 0.839 | 0.871 |
| A549 | -0.622 | -0.335 | +0.287 | 0.858 | 0.879 |
| NCI-H23 | -1.241 | -1.123 | +0.118 | 0.399 | 0.473 |
| NCI-H1792 | -2.219 | -2.136 | +0.082 | 0.908 | 0.921 |

Readout:

- In the pilot, mutation-aware conditioning improved all four tested lines and beat free embedding on 71% of tested conditions.
- In the all-target CV, mutation-aware conditioning remains beneficial overall but is line-specific rather than uniform.
- Absolute logFC R2 remains negative, so the next modeling target is effect magnitude, not just response structure.

## 4. Current conclusion

The Tahoe-15 result is not "mutation-aware response prediction solved." The stronger, defensible conclusion is:

1. The model can learn held-out drug responses when the target line is seen.
2. Single-source cross-line transfer fails for drug effects.
3. Few-shot target controls make mutation-aware transfer useful relative to a free line embedding.
4. The all-target benchmark is complete; the next modeling target is improving effect magnitude and understanding which mutation contexts benefit.

## 5. Next report to build

The all-target CV report is now built: `TAHOE_15LINE_CV_REPORT.md`.

Next reports should focus on:

- effect-size-stratified failure modes;
- richer genotype features (DepMap SNV/CNV and pathway-compressed features);
- all-target response-landscape line recovery, replacing the four-line M3 pilot where needed.
