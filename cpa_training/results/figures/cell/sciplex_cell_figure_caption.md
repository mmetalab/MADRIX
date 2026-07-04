# Figure 2 — sci-Plex 3 A549 unseen-drug generalization

**Files:** `sciplex_cell_figure.pdf` / `.png` / `.tiff`
**Order:** Figure 2 of 5
**Dataset:** sci-Plex 3, A549 only · **Model:** chemCPA + MoLFormer 768-d embeddings

## Caption
**Reconstruction and out-of-distribution generalization of chemCPA on sci-Plex 3 A549.**
Per (drug, dose) condition, R² on top-20 differentially expressed genes in log1p space.
(**A**) Median log-fold-change R² by split (train / valid / OOD held-out drugs). OOD median ≈ **+0.56**.
(**B**) Median mean-expression R² by split (benchmark-level reconstruction).
(**C**) OOD exemplars: Givinostat (HDAC inhibitor, logFC R² ≈ **0.86**) vs Trametinib (MEK inhibitor, logFC R² ≈ **−0.28**).
(**D**) In-silico OOD effect-magnitude screen: Pearson **r = 0.97** between true and predicted mean |logFC| across 12 held-out drugs (`sciplex_ood_screen.csv`).

## Provenance
`cpa_training/plot_sciplex_cell_figure.py`; metrics from `cpa_training/results/metrics.csv`; case-study numbers from `fig_cs2_givinostat_hdac`, `fig_cs3_trametinib_kras`, `fig_cs4_counterfactual` captions.
