# Current Project Frame - chemCPA lung-cancer drug response

> **Status note (2026-07-08).** Scope frame for the active IMPACT analysis. For verified metrics, limitations, and next steps see [`PROJECT_STATUS.md`](PROJECT_STATUS.md).

## One-sentence frame

Develop a mutation-aware conditional perturbation model for lung cancer that uses **Tahoe-100M lung cell lines** for genotype/cross-line learning and **sci-Plex 3 A549** for chemical and dose-response learning, then apply the trained model to lung-cancer scRNA-seq by malignant cell type/state.

## Current scope

| Axis | Dataset | Role | Current state |
|---|---|---|---|
| Chemical / OOD-drug / dose | `datasets/sciplex3_a549_cpa.h5ad` | A549 benchmark, MoLFormer drug encoder, dose-response, in-silico OOD-drug screen | Works well; converged model and case-study figures are usable as the chemical-axis baseline. |
| Mutation / cross-line | `datasets/tahoe_lung_full.h5ad` | 15 lung cancer lines with driver mutations and 379 drugs | Main development scope now. Zero-shot held-out-line is weak; few-shot mutation-aware transfer helps relatively. |
| Tissue application | `datasets/tissue_maynard/maynard2020_cpa_ready_v2.h5ad` | Patient lung-tumor scRNA-seq, malignant compartment, state-specific response prediction | **Complete (V2 + LOPO).** V2 driver/state pipeline and 7-fold leave-one-patient-out validation with state-stratified and program-level concordance. |

## Working decision

Focus on the **15 Tahoe lung lines currently materialized** rather than blocking on the unverified 27-line expansion. The 27-line audit remains documented in [`TAHOE_27LINE_AVAILABILITY.md`](TAHOE_27LINE_AVAILABILITY.md), but the immediate model-development frame is:

1. Report performance for each available Tahoe cell line.
2. Evaluate transfer among the available cell lines.
3. Build a shared mutation-aware model that improves few-shot cross-line transfer.
4. Use sci-Plex 3 A549 to strengthen the chemical/dose axis.
5. Apply the resulting model to lung-cancer scRNA-seq in a cell-type/state-specific way.

## Current scientific read

1. **sci-Plex 3 validates the chemical axis.** chemCPA + MoLFormer predicts strong-signature unseen drugs in A549, with OOD logFC R2 median **0.5599** and useful in-silico ranking.
2. **Tahoe per-line models show the chemical axis works when the line is seen.** 10/14 evaluable lines have positive median logFC R2 for held-out drugs; A549 is strongest.
3. **Single-source cross-line transfer is poor.** A model trained on one line reconstructs its own line but does not transfer drug effects to other lines; off-diagonal logFC R2 is strongly negative.
4. **Few-shot cross-line mutation-aware transfer is the tractable regime.** If target-line controls are available, `MutationEmbedding` beats a free line embedding on **58.2%** of paired held-out drug comparisons (Tahoe-15 all-target CV: 1,460 pairs from 2,920 model rows), but absolute effect magnitude is still weak.
5. **Tissue application is validated under LOPO.** Patient untreated malignant cells anchor predictions; LOPO pooled Pearson ΔX **0.3732** vs pooled training **0.1597**; program-level concordance (EMT r = **0.8247**) and strict TH226 osimertinib Pearson **0.4155** support biological interpretability, not per-cell ground truth.

## Immediate worklist

1. **Authoritative status:** [`PROJECT_STATUS.md`](PROJECT_STATUS.md) and [`LEGACY_INDEX.md`](LEGACY_INDEX.md).
2. **Manuscript package (active):** `build_manuscript_assets.py`, `MANUSCRIPT_RESULTS_DRAFT.md`, Cell figures in `results/figures/main/`.
3. Keep [`FIFTEEN_LINE_MUTATION_AWARE_PLAN.md`](FIFTEEN_LINE_MUTATION_AWARE_PLAN.md), `RESULTS_INDEX.md`, and `TAHOE_RESULTS_PACK.md` as modeling references.
4. Deferred post-manuscript: MoLFormer vs Morgan ablation, alectinib/lorlatinib tissue panel, Hallmark GSEA on LOPO genes, Tahoe-27 expansion.
