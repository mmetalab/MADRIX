# Figure 5 — patient LOPO tissue validation

**Files:** `sec3b_maynard_lopo.pdf` / `.png` / `.tiff`
**Section:** §3b Tissue LOPO · **Order:** Figure 5 of 6
**Dataset:** Maynard 2020 · **Validation:** leave-one-patient-out (7 folds)

## Caption
**Leave-one-patient-out validation of predicted drug responses in tumor tissue.**
(**A**) Per-patient pooled driver/state/class validation: median Pearson ΔX **0.3732** (LOPO) vs **0.1597** (pooled training).
(**B**) EMT program pred–obs scatter across driver-matched drugs; Pearson **r = 0.8247**.
(**C**) State-stratified Pearson heatmap for TH248, TH231, TH226 (EGFR/ALK patients); TH248 Respiration reaches best Pearson **0.5342**.
(**D**) TH226 strict osimertinib case: Pearson ΔX **0.4155**, shared top-20 downregulated genes.

## Limitations
TH226 captures epithelial shutdown but not the observed squamous keratin shift (KRT14/17). TH238 has no on-treatment validation.

## Provenance
`madrix/figures/sec3b_maynard_lopo.py`; `tissue_maynard_lopo/lopo_state_validation.csv`, `lopo_biological_gene_programs.csv`.
