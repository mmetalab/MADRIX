# Manuscript Results — draft (Cell alignment)

Methods draft: [`MANUSCRIPT_METHODS_DRAFT.md`](MANUSCRIPT_METHODS_DRAFT.md). Expanded from `RESULTS_SECTIONS_CELL.md` with claim → evidence → limitation structure. Figures export to `madrix/results/figures/main/`. Build:

```bash
python madrix/build_manuscript_assets.py
```

---

## Results overview

We developed a mutation-aware extension of the compositional perturbation autoencoder (chemCPA) that predicts drug-induced transcriptional changes from basal expression, compound structure (MoLFormer), dose, and genotype/context embeddings. The model is trained on three complementary axes—sci-Plex 3 A549 chemical perturbation, Tahoe lung cell-line compendium, and Maynard 2020 patient tumor scRNA-seq—and evaluated under four regimes: unseen-drug generalization, per-line OOD benchmarking, few-shot cross-line transfer, and leave-one-patient-out tissue validation.

---

## Figure 1 | Mutation-aware compositional perturbation autoencoder for lung cancer

**Claim.** A single architecture can jointly learn chemical, genotypic, and tissue-context axes and support diverse evaluation regimes relevant to lung cancer drug response.

**Evidence.** Panel A summarizes training data scale: sci-Plex 3 A549 (243,373 cells, 5,000 HVGs), Tahoe-15 lung lines (40,707 cells, 15 lines), and Maynard tumor scRNA-seq (19,777 cells, 633 treatment-naïve malignant controls, 7 patients). Panel B shows the chemCPA module graph: basal encoder → latent *z*, MoLFormer drug+dose conditioning, MutationEmbedding on context/genotype, and NB decoder producing ΔX. Panel C maps evaluation splits to Figures 2–6.

**Limitation.** Figure 1 is schematic; hyperparameters and adversarial disentanglement weights are not shown. MoLFormer vs Morgan ablation is in panel F (`panels/sec1_sciplex_chemistry/F_molformer_vs_morgan.*`; Morgan 25 ep vs MoLFormer 150 ep).

**Figure.** `sec0_architecture`

---

## Figure 2 | Unseen-drug generalization on sci-Plex 3 A549

**Claim.** Structure-conditioned chemCPA generalizes to held-out drugs on the chemical perturbation axis, ranking compounds by transcriptional impact.

**Evidence.** Median OOD log-fold-change R² on top-20 DEGs is **0.5599** (train median −0.4007, valid −0.5222). Mean-expression R² medians remain high across OOD/train/valid splits (**0.9785**, **0.9887**, **0.9855**). OOD HDAC inhibitors Pracinostat (**0.9630**), Dacinostat (**0.9333**), and Givinostat (**0.8617**) are accurately predicted. An in-silico counterfactual screen across 12 OOD drugs yields effect-magnitude Pearson **r = 0.9668**.

**Limitation.** Aggregate logFC *means* are negative because weak-effect/low-dose conditions dominate the mean; medians and effect-size stratification are required for interpretation. Morgan fingerprint ablation (panel F): OOD median **0.536** vs MoLFormer **0.560** (25 vs 150 epochs).

**Figure.** `sec1_sciplex_chemistry`

---

## Figure 3 | Tahoe-15 per-line and few-shot genotype conditioning

**Claim.** Line-specific held-out-drug models work when the target line is observed; few-shot mutation embedding improves prediction on that same line relative to a free line lookup.

**Evidence.** Per-line held-out-drug training: **10/14** evaluable lines show positive median logFC R² when the target line is observed (A549 **0.674**). All-target few-shot CV: **2,920** model-condition rows, forming **1,460** paired target-drug comparisons; mutation wins **58.2%** of pairs (median Δ R²_logFC = **0.1498**). Strong gains on **A549** and **SHP-77**. Single-source transfer (supplementary) off-diagonal logFC R² median **-5.4224** — out of main-figure scope.

**Limitation.** Median R²(logFC) remains negative overall in few-shot CV; the model captures response *structure* more reliably than effect *magnitude*. Only 15/27 Tahoe lung lines are materialized.

**Figure.** `sec2_tahoe_genotype`

---

## Figure 4 | Patient tumor scRNA-seq cohort and mutation context

**Claim.** The Maynard tumor scRNA-seq cohort provides patient driver context, malignant transcriptional states, and treatment-naive support for mutation-aware tissue transfer.

**Evidence.** Maynard 2020 V2 contains 19,777 cells harmonized to 5,000 HVGs, with malignant-state groups and clinical driver labels used to define the tissue prediction context. The cohort figure summarizes cell-type annotation, patient driver groups, malignant MP states, treatment-naive support, and marker programs used for downstream validation.

**Limitation.** Treatment-naive support is uneven across patient/state groups, and clinical driver labels do not capture all co-mutations visible in cell-line datasets.

**Figure.** `sec3a_maynard_cohort`

---

## Figure 5 | Leave-one-patient-out tissue validation

**Claim.** Patient-level holdout validation improves over pooled training and yields biologically interpretable concordance at the program and gene-set level, despite imperfect per-cell ground truth.

**Evidence.** LOPO over 7 patients: pooled driver/state/class validation median Pearson ΔX **0.3732** vs pooled training **0.1597**. Strict TH226 osimertinib (EGFR del19): Pearson ΔX **0.4155**, **10 shared top-20 downregulated genes** (RNASE1, MALAT1, CD55, SLC34A2, EMP2, …). TH248 state-stratified EGFR-TKI validation was strongest in Respiration (best Pearson **0.5342**), with MP41/Malignant/Stress also positive (**0.503–0.467**) and Hypoxia/EMT III weaker (**0.301–0.322**). EMT/TGFβ program pred–obs **r = 0.8247**. ALK patient TH231 validated on class-matched TKIs (crizotinib/entrectinib; median Pearson **0.283**).

**Limitation.** TH226 captures epithelial shutdown but not the observed squamous keratin shift (KRT14/17). TH238 has no on-treatment TX validation. Alectinib/lorlatinib are not in Tahoe/sci-Plex training vocabulary—ALK validation uses class proxies.

**Figure.** `sec3b_maynard_lopo`

---

## Figure 6 | Biological interpretation of predicted drug responses in tumor tissue

**Claim.** Predicted responses recapitulate known pathway biology at the gene-program level even when compound-level memorization is impossible.

**Evidence.** EGFR-TKI predictions consistently involve loss of alveolar/secretory programs (AGR2, SERPINA1, SLC34A2) and gain of IFN/stress genes (ISG15, HLA-DRB1). ALK-inhibitor class predictions show antigen-presentation upregulation (CD74) and luminal marker loss despite absent training compounds. V2 driver/cell-state support and pooled TX alignment shown in panels A–D.

**Limitation.** Pooled (non-LOPO) V2 validation can overstate alignment; LOPO is the primary generalization test. Program-level concordance does not imply accurate per-gene magnitudes for all states. Driver-matched drugs are not always top-ranked by magnitude (median within-state rank 14–19 of 27).

**Figure.** `sec3c_maynard_driver`

---

## Limitations (cross-cutting)

1. **Negative aggregate logFC means on Tahoe and weak-effect drugs** — report medians and stratify by effect size; weak disentanglement may contribute.
2. **Line diversity bottleneck** — 15 materialized Tahoe lines limit genotype→effect learning; held-out-line zero-shot fails even with continuous mutation embeddings.
3. **Tissue drug vocabulary gap** — alectinib, lorlatinib, and other clinical TKIs require custom SMILES embedding and retraining for compound-exact validation.
4. **TH226 squamous mismatch** — predicted epithelial shutdown does not capture observed keratinocyte program induction.
5. **TH238** — no on-treatment scRNA-seq for direct validation.
6. **Deferred work** — Hallmark GSEA on LOPO shared genes; Tahoe-27 line expansion; epoch-matched Morgan ablation.

---

## Key quantitative claims

| Claim | Value | Source |
|-------|-------|--------|
| sci-Plex OOD logFC R² (median, top-20) | **0.5599** | `results/metrics.csv` |
| Givinostat OOD logFC R² | **0.8617** | case-study / metrics |
| Pracinostat OOD logFC R² | **0.9630** | case-study / metrics |
| Dacinostat OOD logFC R² | **0.9333** | case-study / metrics |
| OOD effect-magnitude Pearson r | **0.9668** | `sec1_supp_ood_screen` |
| Tahoe few-shot mutation win rate | **58.2%** | `tahoe15_fewshot_cv.csv` |
| Tahoe paired comparisons | **1,460** | `tahoe15_fewshot_cv.csv` |
| Tahoe median Δ R²_logFC | **0.1498** | `tahoe15_fewshot_cv.csv` |
| LOPO pooled Pearson ΔX (matched) | **0.3732** | `lopo_biological_gene_programs.csv` |
| Pooled-training V2 Pearson ΔX | **0.1597** | `celltype_driver_observed_validation.csv` |
| LOPO strict TH226 osimertinib Pearson | **0.4155** | `fold_TH226/observed_validation.csv` |
| EMT program pred–obs correlation | **0.8247** | `lopo_biological_gene_programs.csv` |
| TH248 best state (Respiration) Pearson | **0.5342** | `lopo_state_validation.csv` |

---

## Supplementary materials

See `SUPPLEMENTARY_FIGURES_CELL.md` (S1–S8; six Cell-width graphical exports plus legacy/table/report supplements).

---

## Figure build index

| Main figure | Cell export stem | Caption |
|-------------|------------------|---------|
| 1 | `sec0_architecture` | `sec0_architecture_caption.md` |
| 2 | `sec1_sciplex_chemistry` | `sec1_sciplex_chemistry_caption.md` |
| 3 | `sec2_tahoe_genotype` | `sec2_tahoe_genotype_caption.md` |
| 4 | `sec3a_maynard_cohort` | `sec3a_maynard_cohort_caption.md` |
| 5 | `sec3b_maynard_lopo` | `sec3b_maynard_lopo_caption.md` |
| 6 | `sec3c_maynard_driver` | `sec3c_maynard_driver_caption.md` |

Legacy V1 tissue figure (`maynard_tissue_application`) retained for comparison; not a main manuscript figure.
