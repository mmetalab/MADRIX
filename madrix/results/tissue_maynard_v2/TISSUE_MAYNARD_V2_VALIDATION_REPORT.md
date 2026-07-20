# Maynard V2 observed TX validation report

## Run summary

- Predictions: 1,560
- Observed validation rows: 93
- Validation scopes: pooled_driver_state_class, strict_patient_state_drug
- Malignant states predicted: 12
- Driver-matched prediction rows: 218

- Model directory: ``
- SciPlex harmonized cells: 50000

## Validation scope summary

| Scope | Rows | Median Pearson | Median cosine | Median top100-up | Median top100-down | Median TX cells |
| --- | --- | --- | --- | --- | --- | --- |
| pooled_driver_state_class | 92 | 0.160 | 0.160 | 0.180 | 0.350 | 75.000 |
| strict_patient_state_drug | 1 | 0.197 | 0.196 | 0.210 | 0.550 | 13.000 |

## Driver-matched drug ranking

| Driver | Rows | Median rank | Top-10 fraction |
| --- | --- | --- | --- |
| EGFR | 143 | 32.000 | 0.105 |
| ALK | 10 | 35.500 | 0.400 |
| BRAF | 64 | 46.500 | 0.125 |
| KRAS | 1 | 61.000 | 0.000 |

## Baseline support by malignant state

| Cell state | Groups | Median TN cells | Low-support groups |
| --- | --- | --- | --- |
| Stress | 2 | 40.000 | 0 |
| Protein maturation | 2 | 29.000 | 1 |
| Malignant | 7 | 28.000 | 3 |
| Alveolar | 2 | 27.000 | 1 |
| EMT III | 2 | 25.500 | 1 |
| Interferon/MHC-II (I) | 2 | 23.000 | 1 |
| Secreted I | 2 | 12.500 | 2 |
| Hypoxia | 1 | 12.000 | 1 |
| Respiration | 2 | 11.500 | 2 |
| Cell Cycle - G1/S | 2 | 9.500 | 2 |
| MP41 (Unassigned) | 2 | 6.000 | 2 |
| Secreted II | 2 | 5.500 | 2 |

## Driver summary table

| primary_driver_gene | cell_state_clean | n_predictions | n_matched | matched_mean_rank | unmatched_mean_rank |
| --- | --- | --- | --- | --- | --- |
| ALK | Malignant | 130 | 10 | 30.700 | 33.192 |
| BRAF | Alveolar | 65 | 8 | 45.000 | 31.316 |
| BRAF | Cell Cycle - G1/S | 65 | 8 | 36.250 | 32.544 |
| BRAF | EMT III | 65 | 8 | 50.375 | 30.561 |
| BRAF | Interferon/MHC-II (I) | 65 | 8 | 38.375 | 32.246 |
| BRAF | Protein maturation | 65 | 8 | 44.000 | 31.456 |
| BRAF | Respiration | 65 | 8 | 41.375 | 31.825 |
| BRAF | Secreted I | 65 | 8 | 37.375 | 32.386 |
| BRAF | Stress | 65 | 8 | 41.750 | 31.772 |
| EGFR | Cell Cycle - G1/S | 65 | 11 | 31.909 | 33.222 |
| EGFR | EMT III | 65 | 11 | 30.727 | 33.463 |
| EGFR | Hypoxia | 65 | 11 | 34.182 | 32.759 |
| EGFR | Interferon/MHC-II (I) | 65 | 11 | 34.091 | 32.778 |
| EGFR | MP41 (Unassigned) | 65 | 11 | 43.818 | 30.796 |
| EGFR | Malignant | 195 | 33 | 31.545 | 33.296 |

## Interpretation checkpoint

Observed TX validation is program-level and cohort/state scoped. Negative or weak ranks should be read as limited transfer under sparse patient treatment overlap, not as per-cell ground-truth failure.
