# Maynard LOPO state-stratified validation

Validation restricted to the **same malignant cell state** used for each pseudo-cell prediction.

- Rows: 93 (matched driver drugs: 77).
- Table: `madrix/results/tissue_maynard_lopo/lopo_state_validation.csv`.

## TH248 (EGFR del19) — validation by malignant state

EGFR-TKI predictions validate best in **Respiration** and **MP41 (Unassigned)** states and weakest in **Hypoxia / EMT III / Protein maturation**.

### Top states

| State | Med Pearson |
| --- | --- |
| Respiration | 0.533 |
| MP41 (Unassigned) | 0.503 |
| Malignant | 0.484 |
| Stress | 0.467 |
| Interferon/MHC-II (I) | 0.454 |
| Secreted II | 0.430 |
| Protein maturation | 0.373 |
| EMT III | 0.322 |

### Lowest states

| State | Med Pearson |
| --- | --- |
| Protein maturation | 0.373 |
| EMT III | 0.322 |
| Hypoxia | 0.301 |

## Interpretation

- State stratification shows validation is **not uniform** across tumor programs: metabolic/secretory states align better than EMT/hypoxia.
- Pooled patient-level metrics **average over** these heterogeneous states; state-aware reporting is required for biological claims.
- TH238 (BRAF) has predictions across 8 states but **no evaluable TX cells** per state at current thresholds.
