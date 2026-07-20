# Results sections — Cell manuscript alignment

Draft results narrative mapped to main figures. Follow Cell Press figure guidelines: 174 mm full width, 6–8 pt Arial, capital panel labels, legends in manuscript text (not embedded).

Export path: `madrix/results/figures/main/`. Build all figures:

```bash
python madrix/build_maynard_lopo_state_validation.py
python madrix/build_maynard_lopo_biological_insights.py
python madrix/build_cell_figures.py
```

---

## Figure 1 | Mutation-aware compositional perturbation autoencoder for lung cancer

**Results paragraph (introductory)**

We developed a mutation-aware extension of the compositional perturbation autoencoder (CPA) to predict drug-induced transcriptional changes from basal expression, compound structure, dose, and genotype context. The model integrates three training axes: (i) sci-Plex 3 A549 chemical perturbation for unseen-drug generalization, (ii) Tahoe lung cell-line compendium for cross-line transfer with binary and continuous mutation embeddings, and (iii) patient tumor scRNA-seq for tissue application. MoLFormer embeddings provide compound representations; a mutation embedding module conditions the latent space on driver genotypes and cell-state context.

**Panels**

| Panel | Content | Source |
|-------|---------|--------|
| A | Data axes: sci-Plex (chemical), Tahoe-15 (genotypic), Maynard tumor scRNA-seq (application) | `sec0_architecture` |
| B | CPA architecture: basal encoder, drug+dose, mutation embedding, NB decoder → ΔX | `sec0_architecture` |
| C | Evaluation splits: OOD drug, per-line OOD, few-shot cross-line CV, tissue LOPO | `sec0_architecture` |

**Status:** built (`plot_fig1_architecture.py`).

---

## Figure 2 | Unseen-drug generalization on sci-Plex 3 A549

**Results**

On sci-Plex 3 A549, chemCPA with MoLFormer drug embeddings achieved strong held-out-drug performance (median OOD log-fold-change R² **0.5599**). OOD HDAC inhibitors were predicted accurately — Pracinostat (**0.9630**), Dacinostat (**0.9333**), Givinostat (**0.8617**). An in-silico counterfactual screen across 12 OOD compounds showed predicted vs observed effect magnitude correlation **r = 0.9668**, supporting use of predicted ΔX magnitude for compound ranking.

**Panels**

| Panel | Content | File |
|-------|---------|------|
| A | Train/valid/OOD split performance | `sec1_sciplex_chemistry` |
| B | Mean-expression R² by split | `sec1_sciplex_chemistry` |
| C | OOD HDAC exemplars: Pracinostat, Dacinostat, Givinostat | `sec1_sciplex_chemistry` |
| D | In-silico OOD effect ranking | `sec1_sciplex_chemistry` |

---

## Figure 3 | Tahoe-15 per-line and few-shot genotype conditioning

**Results**

Tahoe-15 lung lines (14 evaluable targets) were used to test line-specific held-out-drug prediction and few-shot genotype conditioning. Per-line held-out-drug training showed positive logFC R² in 10/14 lines when the target line was observed during training (A549 median **0.674**). All-target few-shot cross-validation (28 target/model runs, 2,920 model-condition rows) produced 1,460 paired target-drug comparisons and showed mutation-aware conditioning improved over free embedding in **58.2%** of pairs (median Δ R²_logFC = **0.1498**), with strong gains on **A549** and **SHP-77** — indicating line-specific benefit on the target line. Single-source cross-line transfer (supplementary S3) remains strongly negative and is not the main Figure 3 claim.

**Panels**

| Panel | Content | File |
|-------|---------|------|
| A | Per-line OOD-drug median logFC R² | `sec2_tahoe_genotype` |
| B | Few-shot CV: free vs mutation by target line | `sec2_tahoe_genotype` |
| C | Condition-level mutation benefit | `sec2_tahoe_genotype` |
| D | Mutation win fraction vs effect size | `sec2_tahoe_genotype` |

---

## Figure 4 | Patient tumor scRNA-seq cohort and mutation context

**Results**

We applied the model to Maynard 2020 treatment-naïve and on-treatment lung tumor scRNA-seq (V2 pipeline: malignant state groups × targeted drug panel). The cohort overview establishes conventional scRNA-seq context: cell-type UMAP, patient and malignant-state UMAPs, marker dotplot, program-score violins, and treatment status.

**Panels**

| Panel | Content | File |
|-------|---------|------|
| A | Cell-type and compartment annotation | `sec3a_maynard_cohort` A |
| B | Malignant cells by patient ID | `sec3a_maynard_cohort` B |
| C | Malignant transcriptional states | `sec3a_maynard_cohort` C |
| D | Canonical cell-type marker dotplot | `sec3a_maynard_cohort` D |
| E | Malignant program-score violins by state | `sec3a_maynard_cohort` E |
| F | Treatment status (TN / TX) | `sec3a_maynard_cohort` F |

---

## Figure 5 | Leave-one-patient-out tissue validation

**Results**

Leave-one-patient-out cross-validation held out each patient's TN malignant controls while training on Tahoe, sci-Plex, and remaining patients. Across seven patients, pooled driver/state/class validation improved over pooled training (median Pearson ΔX 0.3732 vs 0.1597). The sole strict patient/drug case (TH226, EGFR del19, osimertinib) showed Pearson ΔX = 0.4155 with **10 shared top-20 downregulated genes** (RNASE1, MALAT1, CD55, SLC34A2, EMP2, etc.), capturing epithelial shutdown though not the observed squamous keratin shift (KRT14/17).

State-stratified validation in TH248 revealed heterogeneous alignment: Respiration was strongest for EGFR-TKI concordance (best Pearson **0.5342**), MP41/Malignant/Stress states remained positive (**0.503–0.467**), and Hypoxia and EMT III states were weaker (**0.301–0.322**). Gene-program analysis across driver-matched drugs identified **EMT/TGFβ** as the most reproducible predicted-vs-observed axis (**r = 0.8247**). ALK-fusion patient TH231 validated on class-matched TKIs (crizotinib/entrectinib; median Pearson **0.283**), with shared down genes including BPIFB1, LCN2, MT1X, PRSS23, and SERPINB3.

**Panels**

| Panel | Content | File |
|-------|---------|------|
| A | LOPO per-patient validation summary | `sec3b_maynard_lopo` A |
| B | EMT program pred–obs scatter (r = 0.8247) | `sec3b_maynard_lopo` B |
| C | State-stratified Pearson heatmap (TH248/TH231/TH226) | `sec3b_maynard_lopo` C |
| D | TH226 shared top-20 downregulated genes | `sec3b_maynard_lopo` D |

**Related:** V2 driver/cell-state support and pooled validation are summarized in Figure 6 (`sec3c_maynard_driver`).

---

## Figure 6 | Biological interpretation of predicted drug responses in tumor tissue

**Results**

Driver-matched drugs were not always top-ranked by predicted response magnitude (median within-state rank 14–19 of 27), but showed better gene-level concordance than off-target kinases. EGFR-TKI predictions consistently involved loss of alveolar/secretory programs (AGR2, SERPINA1, SLC34A2) and gain of IFN/stress genes (ISG15, HLA-DRB1). ALK-inhibitor class predictions recapitulated antigen-presentation upregulation (CD74) and luminal marker loss despite alectinib not being in the training drug vocabulary—supporting class-level rather than compound-memorization generalization.

**Panels**

| Panel | Content | File |
|-------|---------|------|
| A | TN malignant support by driver × state | `sec3c_maynard_driver` A |
| B | Driver-matched vs other drug response scores | `sec3c_maynard_driver` B |
| C | Predicted gene-program heatmap by driver/class | `sec3c_maynard_driver` C |
| D | Observed TX alignment (strict vs pooled) | `sec3c_maynard_driver` D |

---

## Supplementary figures (Cell conventions)

| Fig | Topic | Status |
|-----|-------|--------|
| S1 | Tahoe-15 composition, doses, mutation features | `fig_tahoe_T1_overview` |
| S2 | Full per-line OOD metrics | `perline_ood_drug.csv` |
| S3 | Full transfer matrix + incoming/outgoing summaries | `transfer_matrix.csv` |
| S4 | Few-shot CV robustness (14 targets, seeds) | `tahoe15_fewshot_cv.csv` |
| S5 | Additional sci-Plex OOD examples | case-study figures |
| S6 | Maynard QC, annotation, gene overlap | `maynard_v2_annotation_qc.json` |
| S7 | LOPO biological gene/program table | `lopo_biological_gene_programs.csv` |
| S8 | State-stratified validation table | `lopo_state_validation.csv` |

---

## Key quantitative claims (update from latest runs)

| Claim | Value | Source |
|-------|-------|--------|
| sci-Plex OOD logFC R² (median) | **0.5599** | `metrics.csv` |
| Givinostat OOD logFC R² | **0.8617** | `metrics.csv` |
| Pracinostat OOD logFC R² | **0.9630** | `metrics.csv` |
| Dacinostat OOD logFC R² | **0.9333** | `metrics.csv` |
| OOD effect-magnitude Pearson r | **0.9668** | `sciplex_ood_screen.csv` |
| Tahoe few-shot mutation win rate | **58.2%** | `tahoe15_fewshot_cv.csv` |
| Tahoe paired comparisons | **1,460** | `tahoe15_fewshot_cv.csv` |
| Tahoe median Δ R²_logFC | **0.1498** | `tahoe15_fewshot_cv.csv` |
| LOPO pooled Pearson ΔX (matched) | **0.3732** | `lopo_biological_gene_programs.csv` |
| Pooled-training V2 Pearson ΔX | **0.1597** | `celltype_driver_observed_validation.csv` |
| LOPO strict TH226 osimertinib Pearson | **0.4155** | `fold_TH226/observed_validation.csv` |
| EMT program pred–obs correlation | **0.8247** | `lopo_biological_gene_programs.csv` |
| TH248 best state (Respiration) Pearson | **0.5342** | `lopo_state_validation.csv` |

---

## Outstanding experiments for stronger Cell-level claims

1. **MoLFormer vs Morgan ablation** on sci-Plex OOD split (deferred).
2. **Expanded tissue drug panel** with explicit SMILES for alectinib/lorlatinib.
3. **Pathway enrichment** (Hallmark GSEA) on shared LOPO gene sets.
4. **Tahoe-27 line expansion** — background audit only.
