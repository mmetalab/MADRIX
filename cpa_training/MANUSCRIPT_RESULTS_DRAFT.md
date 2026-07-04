# Manuscript Results — draft (Cell alignment)

Expanded from `RESULTS_SECTIONS_CELL.md` with claim → evidence → limitation structure. Figures export to `cpa_training/results/figures/cell/`. Build:

```bash
python cpa_training/build_manuscript_assets.py
```

---

## Results overview

We developed a mutation-aware extension of the compositional perturbation autoencoder (chemCPA) that predicts drug-induced transcriptional changes from basal expression, compound structure (MoLFormer), dose, and genotype/context embeddings. The model is trained on three complementary axes—sci-Plex 3 A549 chemical perturbation, Tahoe lung cell-line compendium, and Maynard 2020 patient tumor scRNA-seq—and evaluated under four regimes: unseen-drug generalization, per-line OOD benchmarking, few-shot cross-line transfer, and leave-one-patient-out tissue validation.

---

## Figure 1 | Mutation-aware compositional perturbation autoencoder for lung cancer

**Claim.** A single architecture can jointly learn chemical, genotypic, and tissue-context axes and support diverse evaluation regimes relevant to lung cancer drug response.

**Evidence.** Panel A summarizes training data scale: sci-Plex 3 A549 (243,373 cells, 4,586 genes), Tahoe-15 lung lines (~41k cells, 15 lines), and Maynard tumor scRNA-seq (19,777 cells, 633 treatment-naïve malignant controls, 7 patients). Panel B shows the chemCPA module graph: basal encoder → latent *z*, MoLFormer drug+dose conditioning, MutationEmbedding on context/genotype, and NB decoder producing ΔX. Panel C maps evaluation splits to Figures 2–5.

**Limitation.** Figure 1 is schematic; hyperparameters and adversarial disentanglement weights are not shown. MoLFormer vs Morgan ablation is deferred (Supplementary, future work).

**Figure.** `fig1_architecture`

---

## Figure 2 | Unseen-drug generalization on sci-Plex 3 A549

**Claim.** Structure-conditioned chemCPA generalizes to held-out drugs on the chemical perturbation axis, ranking compounds by transcriptional impact.

**Evidence.** Median OOD log-fold-change R² on top-20 DEGs is **≈ +0.56** (train median −0.40, valid −0.52). Mean-expression R² saturates near **0.96** across splits. HDAC inhibitor Givinostat (OOD) achieves logFC R² **≈ 0.86**; MEK inhibitor Trametinib remains negative (**≈ −0.28**). An in-silico counterfactual screen across 12 OOD drugs yields effect-magnitude Pearson **r ≈ 0.97**.

**Limitation.** Aggregate logFC *means* are negative because weak-effect/low-dose conditions dominate the mean; medians and effect-size stratification are required for interpretation. Pathway-specific agents with subtle basal separation (MEK, mTOR, HSP90) remain difficult without genotype context. Morgan fingerprint ablation not yet run.

**Figure.** `sciplex_cell_figure`

---

## Figure 3 | Tahoe-15 per-line and cross-line mutation-aware transfer

**Claim.** Genotype conditioning improves few-shot cross-line transfer but does not rescue zero-shot transfer; benefits are line-specific rather than uniform.

**Evidence.** Per-line held-out-drug training: **10/14** evaluable lines show positive median logFC R² when the target line is observed (A549 strongest). Single-source transfer matrix: off-diagonal logFC R² near zero (genotype-similarity-only transfer rejected). All-target few-shot CV: **2,920** conditions, **58.2%** mutation win rate (mutation beats free embedding; median Δ R²_logFC = **0.15**). Strong gains on A549 and SHP-77; losses on NCI-H23 and SW 1271. Effect-size stratification shows mutation wins concentrate on larger |logFC| conditions.

**Limitation.** Median R²(logFC) remains negative overall; the model captures response *structure* (82% line recovery in M3) more reliably than effect *magnitude*. Only 15/27 Tahoe lung lines are materialized. Tahoe dose axis was constant (log_dose=0) in canonical runs.

**Figure.** `tahoe15_cv_figure`

---

## Figure 4 | Patient tumor scRNA-seq application and leave-one-patient-out validation

**Claim.** Patient-level holdout validation improves over pooled training and yields biologically interpretable concordance at the program and gene-set level, despite imperfect per-cell ground truth.

**Evidence.** Maynard 2020 V2: malignant state groups × targeted drug panel. LOPO over 7 patients: pooled driver/state/class validation median Pearson ΔX **0.37** vs pooled training **0.16**. Strict TH226 osimertinib (EGFR del19): Pearson ΔX **0.42**, **10/10** concordant downregulated genes (RNASE1, MALAT1, CD55, SLC34A2, EMP2, …). TH248 state-stratified: Respiration and Stress malignant states strongest (Pearson **≈ 0.53–0.47**); Hypoxia/EMT III weaker (**≈ 0.30–0.32**). EMT/TGFβ program pred–obs **r ≈ 0.83**. ALK patients validated on class-matched TKIs (crizotinib/entrectinib).

**Limitation.** TH226 captures epithelial shutdown but not the observed squamous keratin shift (KRT14/17). TH238 has no on-treatment TX validation. Alectinib/lorlatinib are not in Tahoe/sci-Plex training vocabulary—ALK validation uses class proxies. Driver-matched drugs are not always top-ranked by magnitude (median within-state rank 14–19 of 27).

**Figures.** `maynard_scrna_story` (cohort), `maynard_lopo_tissue_validation` (LOPO)

---

## Figure 5 | Biological interpretation of predicted drug responses in tumor tissue

**Claim.** Predicted responses recapitulate known pathway biology at the gene-program level even when compound-level memorization is impossible.

**Evidence.** EGFR-TKI predictions consistently involve loss of alveolar/secretory programs (AGR2, SERPINA1, SLC34A2) and gain of IFN/stress genes (ISG15, HLA-DRB1). ALK-inhibitor class predictions show antigen-presentation upregulation (CD74) and luminal marker loss despite absent training compounds. V2 driver/cell-state support and pooled TX alignment shown in panels A–D.

**Limitation.** Pooled (non-LOPO) V2 validation can overstate alignment; LOPO is the primary generalization test. Program-level concordance does not imply accurate per-gene magnitudes for all states.

**Figure.** `maynard_tissue_v2_celltype_driver`

---

## Limitations (cross-cutting)

1. **Negative aggregate logFC means on Tahoe and weak-effect drugs** — report medians and stratify by effect size; weak disentanglement may contribute.
2. **Line diversity bottleneck** — 15 materialized Tahoe lines limit genotype→effect learning; held-out-line zero-shot fails even with continuous mutation embeddings.
3. **Tissue drug vocabulary gap** — alectinib, lorlatinib, and other clinical TKIs require custom SMILES embedding and retraining for compound-exact validation.
4. **TH226 squamous mismatch** — predicted epithelial shutdown does not capture observed keratinocyte program induction.
5. **TH238** — no on-treatment scRNA-seq for direct validation.
6. **Deferred ablations** — MoLFormer vs Morgan fingerprints; Hallmark GSEA on LOPO shared genes; Tahoe-27 line expansion.

---

## Key quantitative claims

| Claim | Value | Source |
|-------|-------|--------|
| sci-Plex OOD logFC R² (median, top-20) | **≈ +0.56** | `results/metrics.csv` |
| Givinostat OOD logFC R² | **≈ 0.86** | case-study / metrics |
| Trametinib OOD logFC R² | **≈ −0.28** | case-study / metrics |
| OOD effect-magnitude Pearson r | **≈ 0.97** | `fig_cs4_counterfactual` |
| Tahoe few-shot mutation win rate | **58.2%** | `tahoe15_fewshot_cv.csv` |
| LOPO pooled Pearson ΔX (matched) | **0.37** | `lopo_biological_gene_programs.csv` |
| LOPO strict TH226 osimertinib Pearson | **0.42** | `fold_TH226/observed_validation.csv` |
| EMT program pred–obs correlation | **0.83** | `lopo_biological_gene_programs.csv` |
| TH248 best state (Respiration) Pearson | **0.53** | `lopo_state_validation.csv` |

---

## Supplementary figures

See `SUPPLEMENTARY_FIGURES_CELL.md` (S1–S8).

---

## Figure build index

| Main figure | Cell export stem | Caption |
|-------------|------------------|---------|
| 1 | `fig1_architecture` | `fig1_architecture_caption.md` |
| 2 | `sciplex_cell_figure` | `sciplex_cell_figure_caption.md` |
| 3 | `tahoe15_cv_figure` | `tahoe15_cv_figure_caption.md` |
| 4 | `maynard_scrna_story`, `maynard_lopo_tissue_validation` | `*_caption.md` |
| 5 | `maynard_tissue_v2_celltype_driver` | `maynard_tissue_v2_celltype_driver_caption.md` |

Legacy V1 tissue figure (`maynard_tissue_application`) retained for comparison; not a main manuscript figure.
