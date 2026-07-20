# Fifteen-line mutation-aware model plan

## Goal

Develop and evaluate a mutation-aware drug perturbation model using the materialized **15 Tahoe-100M lung cancer cell lines** plus **sci-Plex 3 A549**. The model should predict drug-induced transcriptomic response from:

- basal expression;
- drug structure, via MoLFormer embeddings;
- dose, where available;
- mutation/genotype context.

The final application target is lung-cancer scRNA-seq, where predictions will be made for malignant cell types/states.

## Datasets

| Dataset | Role |
|---|---|
| `datasets/tahoe_lung_full.h5ad` | Main mutation/cross-line dataset: 40,707 cells, 15 lung lines, 379 drugs, 516 DMSO controls, 30-driver mutation vector. |
| `datasets/sciplex3_a549_cpa.h5ad` | Chemical/dose benchmark: 243,373 A549 cells, 188 drugs, 5 dose levels, strong OOD-drug performance. |
| `datasets/tissue_maynard/` | Tissue application; V2 malignant-state pipeline and LOPO validation are complete. |

## Current Tahoe line-level performance

Detailed report: [`TAHOE_15LINE_PERFORMANCE_REPORT.md`](TAHOE_15LINE_PERFORMANCE_REPORT.md).

Per-line models were trained separately, holding out roughly 20% of each line's drugs. This tests the in-line chemical axis: "if the model has seen the target line, can it predict held-out drugs for that same line?"

NCI-H460 is present in the h5ad but skipped in the per-line benchmark because it has no usable DMSO controls.

| Line | Held-out drug conditions | Median cells/condition | Median R2 mean | Median R2 logFC | Fraction logFC R2 > 0 |
|---|---:|---:|---:|---:|---:|
| A549 | 18 | 29.0 | 0.977 | 0.674 | 0.889 |
| NCI-H23 | 18 | 26.0 | 0.829 | 0.394 | 0.722 |
| NCI-H1573 | 18 | 26.5 | 0.869 | 0.385 | 0.833 |
| HOP62 | 18 | 28.0 | 0.925 | 0.345 | 0.722 |
| NCI-H1792 | 18 | 28.0 | 0.972 | 0.337 | 0.722 |
| NCI-H2347 | 18 | 28.5 | 0.893 | 0.322 | 0.667 |
| NCI-H2030 | 18 | 27.0 | 0.931 | 0.321 | 0.722 |
| SHP-77 | 18 | 27.0 | 0.949 | 0.219 | 0.611 |
| SW 900 | 18 | 27.5 | 0.912 | 0.034 | 0.500 |
| A-427 | 18 | 28.5 | 0.963 | 0.010 | 0.556 |
| SW 1271 | 36 | 14.0 | 0.914 | -1.480 | 0.194 |
| NCI-H661 | 52 | 10.0 | 0.894 | -1.571 | 0.135 |
| NCI-H2122 | 12 | 6.5 | 0.837 | -1.835 | 0.000 |
| NCI-H596 | 3 | 5.0 | 0.880 | -1.941 | 0.000 |

Interpretation:

- Reconstruction is strong for almost every line.
- Effect prediction, measured by logFC R2, is the discriminating metric.
- 10/14 evaluable lines have positive median logFC R2.
- Thin-control/low-cell lines are hard, but not the whole story: some lines with reasonable depth still transfer poorly.

## Current transfer results

### Single-source transfer

One model per source line was used to predict every target line.

Result: single-source transfer is **line-locked**.

- Diagonal/self performance is strong: median in-line R2 mean is 0.9222.
- Off-diagonal expression reconstruction is sometimes moderate, but off-diagonal drug-effect transfer collapses.
- Median off-diagonal logFC R2 is -5.4224.
- Genotype similarity alone does not explain transfer success.

Best incoming target by median transfer is A549, but even A549's best off-diagonal logFC R2 is still negative. This means the model can partially reconstruct a different line's baseline-like expression but does not transfer drug effect magnitude well.

### Few-shot mutation-aware transfer

Setup: train on source lines plus target-line controls only; hold out target-line drug-treated cells.

**Current canonical result:** the all-target Tahoe-15 CV is complete in
[`TAHOE_15LINE_CV_REPORT.md`](TAHOE_15LINE_CV_REPORT.md). Across 14 evaluable targets,
2,920 model-condition rows form 1,460 paired target-drug comparisons; mutation-aware
conditioning beats the free line embedding in **58.2%** of pairs (median Δ R2 logFC = 0.1498).

The four-line table below is the earlier pilot result retained for history; it is superseded
for paper-level claims by the all-target CV.

| Target line | Free embedding logFC R2 | Mutation logFC R2 | Delta mutation - free | Free R2 mean | Mutation R2 mean |
|---|---:|---:|---:|---:|---:|
| HOP62 | -1.810 | -1.269 | +0.541 | 0.839 | 0.871 |
| A549 | -0.622 | -0.335 | +0.287 | 0.858 | 0.879 |
| NCI-H23 | -1.241 | -1.123 | +0.118 | 0.399 | 0.473 |
| NCI-H1792 | -2.219 | -2.136 | +0.082 | 0.908 | 0.921 |

Interpretation:

- In the pilot, mutation-aware conditioning improved all four tested target lines and beat the free line embedding on 71% of conditions.
- In the canonical all-target CV, the benefit remains positive but line-specific: 58.2% pairwise win rate overall, strong gains on A549/SHP-77, and losses on NCI-H23/SW 1271.
- Absolute logFC R2 is still negative, so the model captures relative structure better than effect magnitude.

## Model-development plan

### Phase 1: canonical 15-line benchmark

Freeze a single benchmark definition:

- Lines: all 15 in `tahoe_lung_full.h5ad`.
- Evaluable lines: all lines with enough controls; NCI-H460 needs a control strategy or exclusion.
- Drug features: MoLFormer embeddings from canonical SMILES.
- Mutation features: current 30-driver vector as baseline.
- Metrics: R2 mean, R2 var, R2 logFC, Pearson logFC, effect-size-stratified logFC.
- Report medians and fraction positive; keep means as secondary diagnostics only.

### Phase 2: full leave-one-line-out and few-shot cross-validation

For each evaluable target line:

1. **Zero-shot held-out-line:** target line drug and control cells held out.
2. **Few-shot target-control:** target line controls in train; target line drug cells held out. **Done for all 14 evaluable targets.**
3. **OOD-drug within target line:** line seen, held-out drugs.

Compare:

- no line/genotype covariate;
- free categorical line embedding;
- k-means mutation-cluster embedding;
- continuous `MutationEmbedding`.

Primary readout:

- Does mutation improve logFC R2 over free embedding in the few-shot regime?
- Which target lines benefit most?
- Does mutation improve response-landscape line recovery?

### Phase 3: improve genotype context

The current 30-driver binary vector is intentionally simple. Next improvements:

- add DepMap SNV/CNV features for the 15 lines;
- encode mutation mechanism if available: GoF, LoF, amplification, deletion;
- test gene-set/pathway compressed genotype features;
- regularize `MutationEmbedding` to avoid overfitting 14 training genotypes.

### Phase 4: integrate sci-Plex 3

sci-Plex 3 should not be treated as a genotype-transfer dataset because it is A549-only. Its role is:

- strengthen/evaluate the chemical OOD-drug axis;
- validate dose-response modeling;
- provide high-depth A549 response signatures;
- optionally pretrain the drug/dose components before Tahoe fine-tuning.

Concrete experiments:

- MoLFormer vs RDKit drug embedding ablation on sci-Plex OOD drugs.
- Dose-response evaluation on sci-Plex 3.
- A549 bridge: compare Tahoe A549 and sci-Plex A549 response structure for shared or chemically similar drugs.

### Phase 5: lung scRNA-seq application

Apply the model to patient lung-cancer scRNA-seq as a **few-shot tissue transfer** problem:

1. Identify malignant epithelial cells.
2. Stratify malignant cells by cell state, for example treatment-naive, residual disease, proliferative, alveolar-regenerative, EMT-like, hypoxic.
3. Use untreated/baseline malignant cells as the target-domain anchor.
4. Map patient genotype or driver class into the model's genotype feature space.
5. Predict drug responses by state and genotype.
6. Validate against observed treatment shifts where available, such as TN to RD or PD.

Reporting unit:

- patient group x driver x malignant state, not individual-cell precision claims.

## Deliverables

1. `line_performance_report`: per-line OOD-drug performance table and figure.
2. `crossline_transfer_report`: source-target transfer matrix and per-target summaries.
3. `fewshot_mutation_report`: mutation vs free embedding for every target line.
4. `sciplex_chemical_report`: OOD-drug and dose-response benchmark.
5. `tissue_application_report`: cell-state-specific predicted response in lung-cancer scRNA-seq.

## Near-term next actions

1. Improve Tahoe effect-magnitude transfer: tune disentanglement/adversarial weights and stratify by true |logFC|.
2. Add richer genotype context for the 15 lines (DepMap SNV/CNV, alteration mechanism, pathway-compressed features).
3. Resolve NCI-H460 control handling: exclude, synthesize a global control baseline, or find valid controls in metadata.
3. Add Pearson/logFC Pearson and effect-size-stratified metrics.
4. Use the parsed Tahoe dose metadata for a dedicated dose-stratified Tahoe analysis if it becomes part of the manuscript.
5. Extend tissue follow-up analyses only after the current Maynard LOPO package is frozen.
