# Figure 6 — biological interpretation in tumor tissue

**Files:** `sec3c_maynard_driver.pdf` / `.png` / `.tiff`
**Section:** §3c Tissue driver · **Order:** Figure 6 of 6
**Dataset:** Maynard 2020 V2 pipeline (pooled training)

## Caption
**Driver-matched drug response predictions in malignant cell states.**
(**A**) Treatment-naïve malignant cell support by driver × transcriptional state.
(**B**) Driver-matched vs off-target kinase response scores (median within-state rank 14–19 of 27 drugs).
(**C**) Predicted gene-program heatmap by driver and drug class.
(**D**) Observed on-treatment alignment: strict patient/drug pairs vs pooled class-proxy validation.

## Key biology
EGFR-TKI predictions involve loss of alveolar/secretory programs (AGR2, SERPINA1, SLC34A2) and gain of IFN/stress genes. ALK validation uses class-matched TKIs (crizotinib/entrectinib) because alectinib/lorlatinib are outside the training vocabulary.

## Provenance
`madrix/figures/sec3c_maynard_driver.py`; `tissue_maynard_v2/celltype_driver_*.csv`.
