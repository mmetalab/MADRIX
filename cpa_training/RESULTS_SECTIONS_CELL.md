# Results sections — Cell manuscript alignment

Draft results narrative mapped to main figures. Follow Cell Press figure guidelines: 174 mm full width, 6–8 pt Arial, capital panel labels, legends in manuscript text (not embedded).

Export path: `cpa_training/results/figures/cell/`. Build all figures:

```bash
python cpa_training/build_maynard_lopo_state_validation.py
python cpa_training/build_maynard_lopo_biological_insights.py
python cpa_training/build_cell_figures.py
```

---

## Figure 1 | Mutation-aware compositional perturbation autoencoder for lung cancer

**Results paragraph (introductory)**

We developed a mutation-aware extension of the compositional perturbation autoencoder (CPA) to predict drug-induced transcriptional changes from basal expression, compound structure, dose, and genotype context. The model integrates three training axes: (i) sci-Plex 3 A549 chemical perturbation for unseen-drug generalization, (ii) Tahoe lung cell-line compendium for cross-line transfer with binary and continuous mutation embeddings, and (iii) patient tumor scRNA-seq for tissue application. MoLFormer embeddings provide compound representations; a mutation embedding module conditions the latent space on driver genotypes and cell-state context.

**Panels**

| Panel | Content | Source |
|-------|---------|--------|
| A | Data axes: sci-Plex (chemical), Tahoe-15 (genotypic), Maynard tumor scRNA-seq (application) | `fig1_architecture` |
| B | CPA architecture: basal encoder, drug+dose, mutation embedding, NB decoder → ΔX | `fig1_architecture` |
| C | Evaluation splits: OOD drug, per-line OOD, few-shot cross-line CV, tissue LOPO | `fig1_architecture` |

**Status:** built (`plot_fig1_architecture.py`).

---

## Figure 2 | Unseen-drug generalization on sci-Plex 3 A549

**Results**

On sci-Plex 3 A549, chemCPA with MoLFormer drug embeddings achieved strong held-out-drug performance (median OOD log-fold-change R² ≈ 0.56). HDAC inhibitors such as Givinostat were predicted accurately (logFC R² ≈ 0.86), whereas pathway-specific agents with weak basal separation (e.g., Trametinib) remained difficult. An in-silico counterfactual screen across 12 OOD compounds showed predicted vs observed effect magnitude correlation r ≈ 0.97, supporting use of predicted ΔX magnitude for compound ranking.

**Panels**

| Panel | Content | File |
|-------|---------|------|
| A | Train/valid/OOD split performance | `sciplex_cell_figure` |
| B | OOD exemplars: Givinostat (strong) vs Trametinib (weak) | `sciplex_cell_figure` |
| C | In-silico OOD effect ranking | `sciplex_cell_figure` |
| D | Mean-expression R² by split | `sciplex_cell_figure` |

---

## Figure 3 | Tahoe-15 per-line and cross-line mutation-aware transfer

**Results**

Tahoe-15 lung lines (14 evaluable targets) were used to test genotype-conditioned transfer. Per-line held-out-drug training showed positive logFC R² in 10/14 lines when the target line was observed during training. Single-source cross-line transfer failed to generalize drug effects (off-diagonal transfer matrix near zero), rejecting genotype-similarity-only transfer. All-target few-shot cross-validation (28 model pairs, 2,920 conditions) showed mutation-aware conditioning improved over free embedding in **58.2%** of paired target-drug conditions (median Δ R²_logFC = 0.15), with strong gains on A549 and SHP-77 and losses on NCI-H23 and SW 1271—indicating line-specific benefit rather than uniform improvement.

**Panels**

| Panel | Content | File |
|-------|---------|------|
| A | Per-line OOD-drug performance | `fig_tahoe_T3_perline` |
| B | 14×14 single-source transfer matrix | `fig_M1_transfer_matrix` / `tahoe15_cv_figure` panel A |
| C | Few-shot CV: free vs mutation by target line | `tahoe15_cv_figure` |
| D | Mutation win fraction vs effect size | `tahoe15_cv_figure` / new stratified panel |

---

## Figure 4 | Patient tumor scRNA-seq application and leave-one-patient-out validation

**Results**

We applied the model to Maynard 2020 treatment-naïve and on-treatment lung tumor scRNA-seq (V2 pipeline: malignant state groups × targeted drug panel). Leave-one-patient-out cross-validation held out each patient's TN malignant controls while training on Tahoe, sci-Plex, and remaining patients. Across seven patients, pooled driver/state/class validation improved over pooled training (median Pearson ΔX 0.37 vs 0.16). The sole strict patient/drug case (TH226, EGFR del19, osimertinib) showed Pearson ΔX = 0.42 with **10/10 concordant downregulated genes** (RNASE1, MALAT1, CD55, SLC34A2, EMP2, etc.), capturing epithelial shutdown though not the observed squamous keratin shift (KRT14/17).

State-stratified validation in TH248 revealed heterogeneous alignment: Respiration and Stress malignant states showed the strongest EGFR-TKI concordance (Pearson ≈ 0.53–0.47), whereas Hypoxia and EMT III states were weaker (≈ 0.30–0.32). Gene-program analysis across driver-matched drugs identified **EMT/TGFβ** as the most reproducible predicted-vs-observed axis (r ≈ 0.83). ALK-fusion patients validated on class-matched TKIs (crizotinib/entrectinib) with shared loss of luminal adeno markers (KRT19, AGR2, CEACAM5).

**Panels**

| Panel | Content | File |
|-------|---------|------|
| A | Tumor scRNA-seq story: annotation, drivers, states | `maynard_scrna_story` |
| B | LOPO per-patient validation summary | `maynard_lopo_tissue_validation` A |
| C | State-stratified Pearson heatmap (TH248/TH231/TH226) | `maynard_lopo_tissue_validation` B |
| D | Program concordance + TH226 shared genes | `maynard_lopo_tissue_validation` C,D |

**Supplementary:** V2 driver/cell-state support and pooled validation (`maynard_tissue_v2_celltype_driver`).

---

## Figure 5 | Biological interpretation of predicted drug responses in tumor tissue

**Results**

Driver-matched drugs were not always top-ranked by predicted response magnitude (median within-state rank 14–19 of 27), but showed better gene-level concordance than off-target kinases. EGFR-TKI predictions consistently involved loss of alveolar/secretory programs (AGR2, SERPINA1, SLC34A2) and gain of IFN/stress genes (ISG15, HLA-DRB1). ALK-inhibitor class predictions recapitulated antigen-presentation upregulation (CD74) and luminal marker loss despite alectinib not being in the training drug vocabulary—supporting class-level rather than compound-memorization generalization.

**Panels**

| Panel | Content | File |
|-------|---------|------|
| A | TN malignant support by driver × state | `maynard_tissue_v2_celltype_driver` A |
| B | Driver-matched vs other drug response scores | `maynard_tissue_v2_celltype_driver` B |
| C | Predicted gene-program heatmap by driver/class | `maynard_tissue_v2_celltype_driver` C |
| D | Observed TX alignment (strict vs pooled) | `maynard_tissue_v2_celltype_driver` D |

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
| sci-Plex OOD logFC R² (median) | ~0.56 | `metrics.csv` |
| Tahoe few-shot mutation win rate | **58.2%** | `tahoe15_fewshot_cv.csv` |
| LOPO pooled Pearson ΔX (matched) | **0.37** | `lopo_biological_gene_programs.csv` |
| LOPO strict TH226 osimertinib Pearson | **0.42** | `fold_TH226/observed_validation.csv` |
| EMT program pred–obs correlation | **0.83** | `lopo_biological_gene_programs.csv` |
| TH248 best state (Respiration) Pearson | **0.53** | `lopo_state_validation.csv` |

---

## Outstanding experiments for stronger Cell-level claims

1. **MoLFormer vs Morgan ablation** on sci-Plex OOD split (deferred).
2. **Expanded tissue drug panel** with explicit SMILES for alectinib/lorlatinib.
3. **Pathway enrichment** (Hallmark GSEA) on shared LOPO gene sets.
4. **Tahoe-27 line expansion** — background audit only.
