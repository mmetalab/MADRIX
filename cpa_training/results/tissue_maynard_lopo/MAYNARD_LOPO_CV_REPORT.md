# Maynard tissue leave-one-patient-out CV report

## Design

- Hold out one patient's TN malignant controls from tissue training.
- Predict drug response for that patient's malignant state groups only.
- Compare predicted ΔX to observed TX shifts (strict patient/drug and pooled driver/class).
- Backbone: Tahoe + capped sci-Plex + remaining patients' TN controls.

- Folds completed: 7.
- Summary: `cpa_training/results/tissue_maynard_lopo/lopo_cv_summary.csv`.

## Per-fold summary

| Patient | Predictions | Validation rows | Strict val | Med matched rank | Strict Pearson | Pooled Pearson |
| --- | --- | --- | --- | --- | --- | --- |
| TH205 | 27 | 6 | 0 | 11.000 | NA | -0.070 |
| TH225 | 27 | 0 | 0 | 27.000 | NA | NA |
| TH226 | 27 | 7 | 1 | 17.000 | 0.416 | -0.251 |
| TH227 | 27 | 13 | 0 | 17.000 | NA | 0.097 |
| TH231 | 27 | 13 | 0 | 19.000 | NA | 0.402 |
| TH238 | 216 | 0 | 0 | 14.000 | NA | NA |
| TH248 | 297 | 54 | 0 | 14.000 | NA | 0.454 |

## Aggregated LOPO validation

| Scope | Rows | Med Pearson | Med cosine | Med top100-up | Matched rows | Matched Pearson |
| --- | --- | --- | --- | --- | --- | --- |
| pooled_driver_state_class | 92 | 0.373 | 0.373 | 0.270 | 76 | 0.373 |
| strict_patient_state_drug | 1 | 0.416 | 0.416 | 0.210 | 1 | 0.416 |

## Strict patient/drug cases (LOPO)

| Patient | Drug | State | TN | TX | Pearson | Cosine | Top100 up | Matched |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| TH226 | Osimertinib (mesylate) | Malignant | 9 | 13 | 0.416 | 0.416 | 0.210 | True |

## Pooled V2 baseline (reference)

- pooled_driver_state_class: n=92, median Pearson=0.160, median top100-up=0.180.
- strict_patient_state_drug: n=1, median Pearson=0.197, median top100-up=0.210.

## Interpretation checkpoint

- Positive strict Pearson means predicted drug ΔX aligns with that patient's observed treatment shift.
- LOPO is harder than pooled training because the held-out patient's TN manifold is unseen during tissue anchoring.
- Use strict validation for per-patient claims; pooled driver/class validation is exploratory.

## Driver-matched rank by patient (LOPO)

| Patient | Preds | Matched | Med rank |
| --- | --- | --- | --- |
| TH205 | 27 | 11 | 11.000 |
| TH225 | 27 | 1 | 27.000 |
| TH226 | 27 | 11 | 17.000 |
| TH227 | 27 | 5 | 17.000 |
| TH231 | 27 | 5 | 19.000 |
| TH238 | 216 | 64 | 14.000 |
| TH248 | 297 | 121 | 14.000 |