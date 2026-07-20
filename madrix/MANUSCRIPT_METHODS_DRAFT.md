# Manuscript Methods — draft (sci-Plex + Tahoe)

Paired with [`MANUSCRIPT_RESULTS_DRAFT.md`](MANUSCRIPT_RESULTS_DRAFT.md). Canonical metrics: [`results/modeling_summary.csv`](results/modeling_summary.csv), [`figures/metrics_contract.py`](figures/metrics_contract.py).

Standalone result panels: [`results/figures/panels/sec1_sciplex_chemistry/`](results/figures/panels/sec1_sciplex_chemistry/), [`results/figures/panels/sec2_tahoe_genotype/`](results/figures/panels/sec2_tahoe_genotype/).

Build panels:

```bash
/opt/miniconda3/envs/cpa/bin/python madrix/figures/panels_v2/build_all_panels.py --stem sec1_sciplex_chemistry
/opt/miniconda3/envs/cpa/bin/python madrix/figures/panels_v2/build_all_panels.py --stem sec2_tahoe_genotype
```

---

## Results summary — sci-Plex 3 and Tahoe-15

### sci-Plex 3 A549 (chemical axis)

MADRIX was trained on 243,373 A549 cells, 188 compounds, and 5,000 highly variable genes (HVGs). Drugs were encoded with frozen MoLFormer transformer embeddings (768-d) from standardized SMILES; dose was modeled as `log_dose`. The data were split into train, validation, and out-of-distribution (OOD) sets: twelve compounds were held out entirely at training (including Belinostat, Dacinostat, Tanespimycin, and Nintedanib); the remaining non-OOD cells were split 90% train / 10% validation.

**Headline generalization:** On held-out compounds, median R² for log1p treatment-induced change (Δlog1p) on the top 20 differentially expressed genes (DEGs) was **0.560** (OOD split). Train and validation medians for the same metric were **−0.40** and **−0.52**, reflecting many weak-effect and low-dose conditions where Δlog1p R² is ill-defined; **medians should be reported rather than means** for this metric.

**Mean-expression accuracy:** Median R² between predicted and observed post-treatment mean expression (top-20 DEGs) remained high across splits: train **0.989**, valid **0.985**, OOD **0.978** — the model reconstructs absolute expression well even when directional change R² is negative on weak conditions.

**Case studies (10 µM, OOD):** Pracinostat **0.963**, Dacinostat **0.933**, Givinostat **0.862** (HDAC inhibitors never seen during training).

**Effect ranking:** An in-silico screen across 12 OOD drugs yielded Pearson **r = 0.967** between true and predicted effect magnitude — relative potency ranking is preserved.

**Representation ablation (supplementary):** RDKit Morgan fingerprints (2048-d, 25 training epochs) achieved OOD median Δlog1p R² **0.536** vs MoLFormer **0.560** at 150 epochs; epoch counts were not matched.

| Metric | Train | Valid | OOD |
|--------|-------|-------|-----|
| Median R² Δlog1p (top-20 DEG) | −0.40 | −0.52 | **0.560** |
| Median R² mean expression (top-20 DEG) | 0.989 | 0.985 | 0.978 |

**Panels:** A (split Δlog1p), B (MoA-ranked accuracy), C (HDAC exemplars), D (OOD effect screen), E (mean-expression splits), F (MoLFormer vs Morgan).

---

### Tahoe-15 lung (genotype axis)

Tahoe lung compendium: 40,707 cells across 15 lines (of 27 available), 379 drugs, 5,000 HVGs, 30-driver binary mutation panel per line. Two evaluation regimes were used:

**1. Per-line held-out-drug models** — For each line, a dedicated model was trained with 20% of drugs held out; the target line was fully observed during training. **10/14** evaluable lines showed positive median Δlog1p R² on held-out drugs; A549 was best (**0.674**). Four lines had negative medians: SW 1271, NCI-H661, NCI-H2122, NCI-H596.

**2. All-target few-shot cross-validation** — For each target line, training used all non-target lines plus DMSO-only cells from the target line; held-out drug perturbations on the target line were evaluated. Genotype conditioning was compared as (i) a free learnable cell-line embedding vs (ii) **MutationEmbedding** (MLP on the 30-driver mutation vector). Across **1,460** paired target×drug comparisons, MutationEmbedding won **58.2%** of pairs; median ΔR²(Δlog1p) = **+0.150**.

**Cross-line zero-shot transfer (limitation):** Training on one line and predicting another without target-line DMSO support failed: off-diagonal transfer Δlog1p R² median **−5.42** (supplementary panel F).

| Regime | Headline |
|--------|----------|
| Per-line OOD | 10/14 lines positive; A549 median **0.674** |
| Few-shot CV | Mutation wins **58.2%**; median ΔR² **+0.150** (n = 1,460 pairs) |
| Cross-line transfer | Off-diagonal median **−5.42** |

**Panels:** A (per-line dot-strip), B (few-shot slopegraph), C (ΔR² raincloud), D (win rate by effect tertile), E (per-line summary bars), F (transfer heatmap).

---

## MADRIX overview

Mutational-Aware is a mutation-aware deep learning framework that predicts how cells respond to drug perturbations by jointly modeling transcriptomic state and genomic context. The model encodes a cell's expression profile into a low-dimensional latent representation while incorporating mutational information (where applicable) to capture differences between cell lines. Representations are disentangled into basal state, perturbation, mutation/context, and other covariates; an adversarial discriminator encourages the basal embedding to remain independent of treatment. Perturbation embeddings are combined with basal latents and decoded into predicted gene expression (negative binomial likelihood on raw counts). Drug structure is encoded via MoLFormer; dose is a continuous covariate. The framework generalizes to **unseen drugs** via structure embeddings; **unseen line backgrounds** are tested via mutation-aware few-shot protocols on Tahoe. Combination therapies and treatment duration were not primary modeled covariates in the current evaluation (sci-Plex uses single-drug perturbations with a dose ladder).

---

## Training data and preprocessing

**sci-Plex 3:** A549-only subset harmonized to 5,000 HVGs with raw UMI counts in `layers['counts']`. DEGs precomputed per drug (`uns['rank_genes_groups_cov']`, key `A549_{drug}`) using Scanpy `rank_genes_groups` (t-test vs vehicle control, `n_genes=50`).

**Tahoe-15:** Lung subset with per-line mutation vectors (`obsm['mutation_features']`, 30 drivers: KRAS, EGFR, TP53, STK11, KEAP1, NF1, BRAF, MET, ALK, ROS1, RET, ERBB2, PIK3CA, PTEN, RB1, CDKN2A, CDKN2B, SMARCA4, ARID1A, NOTCH1, FAT1, NFE2L2, MYC, MDM2, CCND1, FGFR1, FGFR3, SOX2, TERT, ATM).

**Training (sci-Plex Phase-C):** chemCPA with adversarial disentanglement (`reg_adv=10`), 150 epochs, batch size 512, frozen MoLFormer drug embeddings, checkpoint `lightning_logs/sciplex3_a549_molformer/`.

---

## Model evaluation

Model accuracy was evaluated by comparing predicted and observed gene-expression profiles at the perturbation-condition level. For each combination of cell line, compound, dose, and (where applicable) replicate, single-cell profiles were aggregated to condition means in **log1p(count)** space. Predictions used the NB decoder output (`CPA_pred`). Conditions with fewer than five cells were excluded.

Evaluations were reported on **train**, **validation**, and **OOD** splits. For sci-Plex, OOD denotes held-out drugs. For Tahoe per-line models, OOD denotes held-out drugs within each line. For Tahoe few-shot CV, evaluation is on held-out drugs on the target line after training on other lines plus target DMSO.

Three complementary metrics were computed:

1. **R² on mean post-treatment expression** (top-N DEGs) — absolute profile reconstruction.
2. **R² on Δlog1p** (difference of mean log1p expression vs matched vehicle control, top-N DEGs) — treatment-induced change; primary generalization metric.
3. **Pearson correlation** of effect magnitudes (supplementary ranking screen for sci-Plex OOD drugs).

Primary headline uses **top-20 DEGs**; top-10 and top-50 were also computed.

---

## Coefficient of determination

For each perturbation condition, R² was calculated across genes in the evaluated set:

\[
R^2 = 1 - \frac{\sum_{g=1}^{G} (y_g - \hat{y}_g)^2}{\sum_{g=1}^{G} (y_g - \bar{y})^2}
\]

where \(y_g\) is observed expression (or Δlog1p), \(\hat{y}_g\) is predicted, \(\bar{y}\) is the mean of observed values across evaluated genes, and \(G\) is the number of genes. Mean condition-level R² was summarized by the **median** across conditions within each split.

**Panel:** sci-Plex A; Tahoe A (per-line), B–D (few-shot).

---

## Mean-expression evaluation

For each condition, mean expression of gene \(g\) was:

\[
\mu_g = \frac{1}{n} \sum_{j=1}^{n} \log(1 + x_{jg})
\]

where \(n\) is cells in the condition and \(x_{jg}\) is raw UMI count. R² was computed between predicted and observed \(\mu_g\) vectors (top-N DEGs).

**Panel:** sci-Plex E.

---

## Log1p treatment-change evaluation

Treatment-induced change for gene \(g\) was defined as the difference of condition-mean log1p expression between perturbed and matched vehicle-treated controls:

\[
\Delta\log(1+x)_g = \mu_{\text{perturbed},g} - \mu_{\text{control},g}
\]

R² was computed between predicted and observed Δlog1p vectors per condition (top-N DEGs). This metric captures directional transcriptional change without ratio instability at low counts. (Implementation uses natural-log log1p, not log₂ fold change.)

**Panels:** sci-Plex A, C, D; Tahoe A–D.

---

## Differential-expression performance

DEGs were identified per perturbation condition using Scanpy `rank_genes_groups` with a **two-sample t-test** against matched vehicle controls (`reference=control`, `n_genes=50`). Performance was evaluated on the **top 10, 20, or 50** ranked genes (headline: **top 20**). No additional adjusted P-value or fold-change cutoff was applied beyond rank-based selection.

\[
R^2_{\text{DEG}} = 1 - \frac{\sum_{g \in D} (\Delta_g - \hat{\Delta}_g)^2}{\sum_{g \in D} (\Delta_g - \text{mean}(\Delta_D))^2}
\]

where \(D\) is the top-N DEG set.

---

## Mutation-aware performance evaluation

On Tahoe-15, genotype conditioning was compared using (i) a standard learnable **cell-line embedding** (`free`) and (ii) **MutationEmbedding**, which maps each line's 30-gene binary driver vector through an MLP to a latent context vector (`mutation_embedding.py`). Under all-target few-shot training (non-target lines + target DMSO only):

\[
\Delta R^2_{\text{mut}} = R^2_{\text{MutationEmbedding}} - R^2_{\text{free}}
\]

Reported as paired win rate and median ΔR² on Δlog1p (top-20 DEGs) across target×drug pairs. Stratified analysis by observed effect-size tertile showed gains concentrated on strong-effect conditions (panel D).

Mutation-dependent response differences between mutant and wild-type cohorts within the same line were not directly observed in Tahoe; the comparison is between embedding strategies on the same lines, not separate mutant/WT replicates.

**Panels:** Tahoe B, C, D.

---

## Drug embedding ablation

MoLFormer (768-d, frozen) was compared to RDKit Morgan fingerprints (2048-d) on sci-Plex OOD split. Morgan model trained 25 epochs vs 150 for MoLFormer; results are indicative, not epoch-matched.

**Panel:** sci-Plex F.

---

## Software

Python 3 with Scanpy, scvi-tools/cpa-tools, PyTorch Lightning, scikit-learn (`r2_score`), and RDKit (Morgan ablation). Analysis scripts: `run_phase_c.py`, `run_perline.py`, `run_tahoe15_fewshot_cv.py`, `build_modeling_summary.py`.
