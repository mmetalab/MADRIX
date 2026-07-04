# Maynard tissue drug-response application report

- Run status: completed corrected dose-aware full Maynard tissue run.
- CPA dose convention: controls use `cpa_dose=0.0`; Tahoe/tissue drug perturbations use `cpa_dose=1.0`.
- Prediction rows: 2,208
- Patients: 8
- Drugs: 46
- Malignant states: 27
- Observed treated-tissue evaluation rows: 1
- Output CSV: `cpa_training/results/tissue_maynard/tissue_predictions.csv`
- Ranking CSV: `cpa_training/results/tissue_maynard/tissue_state_drug_rankings.csv`
- Delta matrix: `cpa_training/results/tissue_maynard/tissue_predicted_deltaX.npz`
- Observed evaluation CSV: `cpa_training/results/tissue_maynard/tissue_observed_tx_evaluation.csv`
- Saved model: `lightning_logs/maynard_tissue_mutation_cpa/model.pt`
- Training history: `lightning_logs/maynard_tissue_mutation_cpa/history.csv`
- Figure outputs: `cpa_training/results/figures/cell/maynard_tissue_application.pdf`, `.tiff`, `.png`

Interpretation: predictions are tissue-domain in-silico deltas from TN malignant baseline profiles. RD/PD cells are reserved for program-level validation and are not used for training.

## Tahoe validation during tissue adaptation

- Best validation checkpoint: epoch 39 with `val_r2_mean=0.546870` and `val_r2_var=0.034689`.
- Final validation checkpoint: epoch 79 with `val_r2_mean=0.542822`, `val_r2_var=0.037154`, `disnt_basal=0.098318`, and `disnt_after=0.751755`.
- The final epochs primarily improved basal disentanglement while keeping validation R2 near the epoch-40 peak.

## Tissue prediction ranking

Ranking score is `response_score = pred_delta_l2`, the magnitude of the predicted TN baseline to drug-treated expression delta.

Top drugs by mean response score across all patient/state groups:

| Drug | Mean response score |
|---|---:|
| Lapatinib ditosylate | 4.3070 |
| Fostamatinib (disodium hexahydrate) | 4.2913 |
| Cabozantinib (S-malate) | 4.2891 |
| Neratinib (maleate) | 4.2868 |
| Almonertinib (hydrochloride) | 4.2860 |
| Almonertinib (mesylate) | 4.2804 |
| Erlotinib | 4.2801 |
| Trametinib | 4.2790 |
| Trametinib (DMSO_TF solvate) | 4.2789 |
| Tirabrutinib (hydrochloride) | 4.2776 |

Top EGFR-driver drugs by mean response score:

| Drug | Mean response score |
|---|---:|
| Lapatinib ditosylate | 4.3217 |
| Fostamatinib (disodium hexahydrate) | 4.3076 |
| Almonertinib (hydrochloride) | 4.3071 |
| Cabozantinib (S-malate) | 4.3061 |
| Futibatinib | 4.3048 |
| Neratinib (maleate) | 4.3034 |
| Erlotinib | 4.3003 |
| Trametinib | 4.2976 |
| Tirabrutinib (hydrochloride) | 4.2976 |
| Trametinib (DMSO_TF solvate) | 4.2973 |

Drug-specific separation across patient/state groups is nonzero after the dose fix: median within-group L2 score SD is `0.02067`, median mean gene-wise SD is `0.00078`, and median max-pair delta spread is `1.01076`.

## Observed treated-tissue check

- Median Pearson(predicted delta, observed TX-TN delta): 0.218
- Median cosine(predicted delta, observed TX-TN delta): 0.219
- Median top-100 up-gene overlap: 0.230
- Matched validation row: TH226 EGFR malignant TN-to-osimertinib, 9 TN cells and 13 treated cells.

This check only scores patient/state/drug combinations with matched TN and treated malignant cells, so it is intentionally sparse for Maynard.
