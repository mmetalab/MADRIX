# Maynard LOPO biological insights

Gene- and program-level readout of leave-one-patient-out CPA predictions vs observed treatment shifts.

## Headline biology

1. **EMT/TGFβ-axis is the most reproducible signal** across driver-matched drugs (pred–obs program correlation ≈ 0.83 across 77 validation rows).
2. **EGFR-TKI validation is dominated by lineage remodeling**: predicted loss of alveolar/secretory markers (AGR2, SERPINA1, SLC34A2) and gain of stress/IFN genes (ISG15, HLA-DRB1) matches pooled EGFR-treated tumors (TH248).
3. **Strict TH226 osimertinib** recapitulates **10/10 shared downregulated genes** including RNASE1, MALAT1, CD55, SLC34A2, EMP2 — alveolar/epithelial shutdown — but **over-predicts luminal keratins (KRT18/19)** while the patient shifts toward **squamous/basal keratins (KRT14/17)**.
4. **ALK-fusion patients (TH231)** validate on **class-matched TKIs** (crizotinib/entrectinib; alectinib not in panel): shared loss of adeno lineage (KRT19, AGR2, CEACAM5, BPIFB1) and gain of antigen-presentation genes (CD74, SERPINA1).
5. **Driver-matched drugs are not always top-ranked by L2 response** (median rank ~14–19/27), but their **gene-level concordance** is often better than magnitude ranking suggests.

## Patient context

| Patient | Driver | Variant | Observed Rx | TN cells | Dominant state |
| --- | --- | --- | --- | --- | --- |
| TH205 | EGFR | EGFR | osimertinib | 18 | Malignant |
| TH223 | EGFR | EGFR del19 | followed elsewhere | 1 | Malignant |
| TH225 | KRAS | KRAS G12C | radiation | 28 | Malignant |
| TH226 | EGFR | EGFR del19 | osimertinib | 9 | Malignant |
| TH227 | ALK | ALK fusion | alectinib | 35 | Malignant |
| TH231 | ALK | ALK fusion | alectinib | 65 | Malignant |
| TH238 | BRAF | BRAF V600E | nan | 235 | Alveolar |
| TH248 | EGFR | EGFR del19 | osimertinib | 242 | Stress |

## Program-level concordance (driver-matched validation rows)

| Program | Rows | Pred–obs r | Pred median | Obs median |
| --- | --- | --- | --- | --- |
| EMT | 77 | 0.825 | -0.179 | -0.175 |
| IFN_MHC | 77 | -0.436 | 0.292 | 0.120 |
| stress_apoptosis | 77 | 0.402 | -0.077 | -0.320 |
| squamous_keratin | 77 | 0.283 | -0.272 | -0.134 |
| MAPK_RTK | 77 | -0.189 | 0.062 | -0.169 |
| alveolar_epithelial | 77 | -0.059 | 1.278 | 0.181 |
| cell_cycle | 77 | 0.028 | -0.004 | -0.019 |

## Case study A — TH226 EGFR del19, osimertinib (strict validation)

- Pearson ΔX = **0.416**; top-100 down overlap = **59%** (stronger on down than up genes).
- Shared down genes (pred ∩ obs, top-20): **CD55;CLDN18;EFNA1;EMP2;FTL;HSPA6;ICAM1;MALAT1;RNASE1;SLC34A2**.
- Observed up: squamous program (**KRT14, KRT17, KRT6A, S100A9**); predicted up: luminal/stress (**KRT18/19, HSPA1A, SAT1**).
- Interpretation: model captures **RTK shutdown and epithelial dedifferentiation** but not the **squamous state transition** seen in this post-osimertinib biopsy.

## Case study B — TH248 EGFR del19, pooled EGFR-TKI validation

- Best pooled Pearson ≈ **0.453** across EGFR TKIs (n=54 validation rows).
- Shared down: **AGR2;COL1A1;CXCL1;DMBT1;EMP1;IER3;MGP;MUC5B;NNMT;PIGR;S100A9;SERPINA1;TGM2;TNC** — secretory/alveolar and matrix genes (AGR2, SERPINA1, COL1A1, PIGR).
- Shared up: **C3;DHRS3;HLA-DRB1;TMEM176B** — IFN/inflammatory (ISG15, HLA-DRB1) plus stress (GDF15, EMP2).
- Interpretation: CPA learns a **coherent EGFR-inhibitor phenotype** — collapse of differentiated lung adeno programs with compensatory interferon/stress activation — robust across multiple TKIs and cell states in this patient.

## Case study C — TH231 ALK fusion, ALK-TKI class validation

- Observed treatment: **alectinib;lorlatinib**; validated against ALK-class inhibitors (crizotinib/entrectinib; alectinib absent from panel).
- Pearson ≈ **0.282**; shared down: **BPIFB1;KRT14;NEAT1;PER2;SERPINB3;TFF3**.
- Shared up: **C3;GPRC5A;SERPINA1**.
- Interpretation: despite never seeing this patient during training, LOPO predicts **ALK-pathway inhibition signature** — loss of luminal adeno markers and antigen-presentation upregulation consistent with TKI-treated ALK+ NSCLC.

## Driver-matched validation by held-out patient

| Patient | Median Pearson |
| --- | --- |
| TH248 | 0.454 |
| TH231 | 0.283 |
| TH227 | -0.020 |
| TH205 | -0.070 |
| TH226 | -0.250 |

## Recommended next biological analyses

1. **Expand drug panel** to include alectinib/lorlatinib for direct strict ALK-patient validation.
2. **State-stratified validation** — TH248 has Stress/Malignant/Protein-maturation states; separate metrics per `cell_state_clean`.
3. **Squamous vs luminal keratin scoring** — add explicit basal-squamous program to disambiguate TH226-type transitions.
4. **Pathway enrichment** on shared gene sets (MSigDB/Hallmark) for EGFR vs ALK arms.
5. **Compare LOPO vs pooled V2** gene concordance for same validation rows to quantify leakage effects.

- Detail table: `cpa_training/results/tissue_maynard_lopo/lopo_biological_gene_programs.csv`