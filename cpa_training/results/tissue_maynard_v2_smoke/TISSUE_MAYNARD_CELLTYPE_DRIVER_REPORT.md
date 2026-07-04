# Maynard V2 cell-type/driver drug-response report

- Run status: completed V2 cell-state/driver prediction export.
- Predictions: 6
- Top gene-delta rows: 1,200
- Patients: 2
- Primary drivers: 2
- Malignant cell states: 1
- Drugs: 3
- Strict/pooled observed validation rows: 3
- Model: `lightning_logs/maynard_tissue_celltype_driver_cpa_smoke/model.pt`
- History: `lightning_logs/maynard_tissue_celltype_driver_cpa_smoke/history.csv`

V2 uses strict clinical driver parsing from `genetic_hormonal_features`; treatment labels are used only for observed validation.

## Baseline support

- Predictable TN malignant groups: 24.
- Low-support predicted groups: 14.
- Median TN cells per predicted group: 17.5.

## Driver-matched drug checks

- Driver-matched prediction rows: 3.
- Median driver-matched rank: 2.00

Top driver-drug mean response scores:

| Driver | Drug | Class | Mean score |
|---|---|---|---:|
| EGFR | Erlotinib | EGFR_TKI | 8.4120 |
| EGFR | Gefitinib | EGFR_TKI | 8.4118 |
| EGFR | Osimertinib (mesylate) | EGFR_TKI | 8.4084 |
| KRAS | Osimertinib (mesylate) | EGFR_TKI | 7.3043 |
| KRAS | Erlotinib | EGFR_TKI | 7.3014 |
| KRAS | Gefitinib | EGFR_TKI | 7.2928 |

## Observed TX validation

- pooled_driver_state_class: n=3, median Pearson=-0.145, median cosine=-0.146, median top100-up overlap=0.230.