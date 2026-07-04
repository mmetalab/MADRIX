# Figure 4 — patient LOPO tissue validation

**Files:** `maynard_lopo_tissue_validation.pdf` / `.png` / `.tiff`
**Order:** Figure 4 of 5
**Dataset:** Maynard 2020 · **Validation:** leave-one-patient-out (7 folds)

## Caption
**Leave-one-patient-out validation of predicted drug responses in tumor tissue.**
(**A**) Per-patient pooled driver/state/class validation: median Pearson ΔX **0.37** (LOPO) vs **0.16** (pooled training).
(**B**) State-stratified Pearson heatmap for TH248, TH231, TH226 (EGFR/ALK patients).
(**C**) Gene-program concordance across driver-matched drugs; EMT/TGFβ program pred–obs **r ≈ 0.83**.
(**D**) TH226 strict osimertinib case: Pearson ΔX **0.42**, 10/10 concordant downregulated genes.

## Limitations
TH226 captures epithelial shutdown but not the observed squamous keratin shift (KRT14/17). TH238 has no on-treatment validation.

## Provenance
`cpa_training/plot_maynard_lopo_cell_figures.py`; `tissue_maynard_lopo/lopo_state_validation.csv`, `lopo_biological_gene_programs.csv`.
