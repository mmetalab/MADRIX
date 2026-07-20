# Figure 2 — sci-Plex 3 A549 unseen-drug generalization

**Files:** `sec1_sciplex_chemistry.pdf` / `.png` / `.tiff`
**Section:** §1 Chemistry · **Order:** Figure 2 of 6
**Dataset:** sci-Plex 3, A549 only · **Model:** chemCPA + MoLFormer 768-d embeddings

## Caption
**Reconstruction and out-of-distribution generalization of chemCPA on sci-Plex 3 A549.**
Per (drug, dose) condition, R² on top-20 differentially expressed genes in log1p space.
(**A**) Median log-fold-change R² by split (train / valid / OOD held-out drugs). OOD median **0.5599**.
(**B**) Median mean-expression R² by split (benchmark-level reconstruction).
(**C**) OOD HDAC exemplars at 10 µM: Pracinostat (logFC R² **0.9630**), Dacinostat (**0.9333**), Givinostat (**0.8617**).
(**D**) In-silico OOD effect-magnitude screen: Pearson **r = 0.9668** between true and predicted mean |logFC| across 12 held-out drugs (`sciplex_ood_screen.csv`).

## Provenance
`madrix/figures/sec1_sciplex_chemistry.py`; metrics from `madrix/results/metrics.csv`; case-study numbers from `sec1_supp_leaderboard`, `sec1_supp_ood_screen` captions.
