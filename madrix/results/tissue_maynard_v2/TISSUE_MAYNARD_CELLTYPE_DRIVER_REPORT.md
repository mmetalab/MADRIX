# Maynard V2 cell-type/driver drug-response report

- Run status: completed V2 cell-state/driver prediction export.
- Predictions: 1,560
- Top gene-delta rows: 312,000
- Patients: 7
- Primary drivers: 4
- Malignant cell states: 12
- Drugs: 65
- Strict/pooled observed validation rows: 93
- Prediction CSV: `madrix/results/tissue_maynard_v2/celltype_driver_predictions.csv`
- Top gene-delta CSV: `madrix/results/tissue_maynard_v2/celltype_driver_gene_deltas_top.csv.gz`
- Delta matrix: `madrix/results/tissue_maynard_v2/celltype_driver_deltaX.npz`
- Observed validation CSV: `madrix/results/tissue_maynard_v2/celltype_driver_observed_validation.csv`
- Driver-match summary CSV: `madrix/results/tissue_maynard_v2/driver_matched_rank_summary.csv`
- Baseline support CSV: `madrix/results/tissue_maynard_v2/celltype_driver_support.csv`
- Model: `lightning_logs/maynard_tissue_celltype_driver_cpa/model.pt`
- History: `lightning_logs/maynard_tissue_celltype_driver_cpa/history.csv`

V2 uses strict clinical driver parsing from `genetic_hormonal_features`; treatment labels are used only for observed validation.

## Training

- Best validation checkpoint: epoch 74, `val_r2_mean=0.572622`.
- Final validation checkpoint: epoch 79, `val_r2_mean=0.572110`, `disnt_basal=1.104211`.

## Baseline support

- TN malignant support groups: 48 total; 24 eligible for prediction at min_predict_cells=8.
- Low-support eligible prediction groups: 14.
- Median TN cells among eligible prediction groups: 17.5.

## Driver-matched drug checks

- Driver-matched prediction rows: 218.
- Median driver-matched rank: 38.00

Top driver-drug mean response scores:

| Driver | Drug | Class | Mean score |
|---|---|---|---:|
| ALK | Fedratinib (SAR302503, TG101348) | multikinase | 5.0800 |
| ALK | Crizotinib (PF-02341066) | ALK_ROS1_TKI | 5.0336 |
| ALK | Lapatinib ditosylate | ERBB2_EGFR_TKI | 5.0289 |
| ALK | Neratinib (maleate) | ERBB2_EGFR_TKI | 5.0279 |
| ALK | Trametinib (GSK1120212) | BRAF_MEK | 5.0241 |
| ALK | Sorafenib Tosylate | other | 5.0234 |
| ALK | Bosutinib (SKI-606) | other_kinase | 5.0184 |
| ALK | Gandotinib (LY2784544) | other_kinase | 5.0129 |
| ALK | Fostamatinib (disodium hexahydrate) | multikinase | 5.0091 |
| ALK | Regorafenib | multikinase | 5.0086 |
| ALK | Larotrectinib sulfate | other_kinase | 5.0084 |
| ALK | Cerdulatinib (PRT062070, PRT2070) | other_kinase | 5.0072 |

## Observed TX validation

- pooled_driver_state_class: n=92, median Pearson=0.160, median cosine=0.160, median top100-up overlap=0.180.
- strict_patient_state_drug: n=1, median Pearson=0.197, median cosine=0.196, median top100-up overlap=0.210.
