# Results figures — modeling provenance

This folder contains the **modeling/evaluation** figures for the two in-scope datasets:

- **sci-Plex 3 A549** — chemical axis, OOD-drug and dose-response evaluation.
- **Tahoe-100M lung** — genotypic/cross-line axis, held-out-line, per-line, and few-shot mutation-aware transfer.

For the complete grouped index, use [`RESULTS_INDEX.md`](RESULTS_INDEX.md). Data-exploration figures live separately in [`../../../datasets/exploration/`](../../../datasets/exploration/).

## sci-Plex 3 A549 — chemical axis

Dataset: `datasets/sciplex3_a549_cpa.h5ad` — 243,373 cells x 5,000 HVG, raw counts, A549 only.

Model: chemCPA with NB decoder, MoLFormer 768-d drug embeddings, no cell-line covariate.

Checkpoint: `lightning_logs/sciplex3_a549_molformer`, early-stopped at epoch 119.

Headline:
- Validation R²(mean) = 0.87; DEG R²(mean) median 0.98-0.99 across splits.
- Held-out-drug OOD logFC R² median = +0.56.
- Givinostat OOD HDAC-i logFC R² = 0.86; Trametinib OOD MEK-i logFC R² = -0.28.
- In-silico OOD-drug effect ranking r = 0.97.

Figures:
- `fig1_train_dynamics`
- `fig2_eval_accuracy`
- `fig3_eval_latent`
- `fig_cs1_leaderboard`
- `fig_cs2_givinostat_hdac`
- `fig_cs3_trametinib_kras`
- `fig_cs4_counterfactual`

Metrics: `../metrics.csv`.

## Tahoe-100M lung — genotypic and cross-line axis

Dataset: `datasets/tahoe_lung_full.h5ad` — 40,707 cells x 5,000 HVG, 15 lung lines, 379 drugs, 516 DMSO controls, 30-driver mutation vector.

Model family: chemCPA with MoLFormer drug embeddings; genotype variants include no covariate, k-means mutation cluster, and continuous `MutationEmbedding`.

Headline:
- Zero-shot held-out A549: genotype conditioning hurts effect prediction at 15 lines.
- Per-line OOD-drug models: chemical axis works when the target line is seen.
- Few-shot cross-line transfer: mutation-aware conditioning beats a free line embedding on 71% of conditions, with response-landscape line recovery of 82%.

Figures:
- `fig_tahoe_T1_overview`
- `fig_tahoe_T2_training`
- `fig_phase2b_continuous_a549`
- `fig_tahoe_T3_perline`
- `fig_M1_transfer_matrix`
- `fig_M2_fewshot_mutation`
- `fig_M3_response_landscape`
- `fig_phase2_mutaware_a549` is superseded thin-data history, kept for provenance.

Metrics: `../phase2b_a549.csv`, `../perline_ood_drug.csv`, `../transfer_matrix.csv`, `../phase2_fewshot.csv`, `../m3_deltaX.npz`.

## Current frame

The current project frame is: **chemical OOD works on sci-Plex; Tahoe-15 is the active mutation-aware development scope; zero-shot genotype synthesis is weak; few-shot mutation-aware cross-line transfer is the promising regime; the next work is all-target Tahoe-15 cross-validation plus richer genotype features.**
