# Maynard tissue drug-response application report

- Prediction rows: 3
- Patients: 1
- Drugs: 3
- Observed treated-tissue evaluation rows: 0
- Output CSV: `cpa_training/results/tissue_maynard_smoke_dosefix/tissue_predictions.csv`
- Ranking CSV: `cpa_training/results/tissue_maynard_smoke_dosefix/tissue_state_drug_rankings.csv`
- Delta matrix: `cpa_training/results/tissue_maynard_smoke_dosefix/tissue_predicted_deltaX.npz`
- Observed evaluation CSV: `cpa_training/results/tissue_maynard_smoke_dosefix/tissue_observed_tx_evaluation.csv`

Interpretation: predictions are tissue-domain in-silico deltas from TN malignant baseline profiles. RD/PD cells are reserved for program-level validation and are not used for training.