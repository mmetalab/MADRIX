# Maynard tissue drug-response application report

- Prediction rows: 48
- Patients: 8
- Drugs: 1
- Observed treated-tissue evaluation rows: 1
- Output CSV: `cpa_training/results/tissue_maynard_smoke_eval/tissue_predictions.csv`
- Ranking CSV: `cpa_training/results/tissue_maynard_smoke_eval/tissue_state_drug_rankings.csv`
- Delta matrix: `cpa_training/results/tissue_maynard_smoke_eval/tissue_predicted_deltaX.npz`
- Observed evaluation CSV: `cpa_training/results/tissue_maynard_smoke_eval/tissue_observed_tx_evaluation.csv`

Interpretation: predictions are tissue-domain in-silico deltas from TN malignant baseline profiles. RD/PD cells are reserved for program-level validation and are not used for training.

## Observed treated-tissue check

- Median Pearson(predicted delta, observed TX-TN delta): 0.410
- Median cosine(predicted delta, observed TX-TN delta): 0.410
- Median top-100 up-gene overlap: 0.270

This check only scores patient/state/drug combinations with matched TN and treated malignant cells, so it is intentionally sparse for Maynard.