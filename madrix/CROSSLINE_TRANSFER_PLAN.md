# Cross-line transfer of drug response — mutation-aware, cell-line-specific (plan + figures)

**Goal.** A **mutation-aware, cell-line-specific** model that predicts drug→gene-expression response, evaluated by **cross-cell-line transfer** ("train on line(s), test on another line") rather than zero-shot held-out genotype synthesis (the Phase-2b `MutationEmbedding` extrapolation that failed). Figures aligned to the two reference papers (TranSiGen, PRnet).

## Paradigm change
- **Drop:** zero-shot held-out-line (predict an unseen line purely from its mutation vector). It failed because, at 15 lines, genotype conditioning is redundant with the basal state and extrapolates badly.
- **Adopt:** **cross-line transfer** — measure how a drug-response model trained on some line(s) predicts a *different* line, and use **genotype** to explain/condition the transfer. This is the literature's **"Unseen cell line"** axis (PRnet) / **cell-blind** transfer (TranSiGen), framed as a transfer study.

## Two phases (decided: matrix first, then model)

### Phase 1 — pairwise transfer matrix (single-line sources)
Train one chemCPA per source line (all its drugs, MoLFormer, no covariate), predict **every** line through it, score shared drugs (top-20 DEG R²(mean)/R²(logFC)). Diagonal = in-line ceiling; off-diagonal = transfer. Script: `run_transfer_matrix.py` → `results/transfer_matrix.csv`.

> **Probe finding (verified before the full run):** a **single-line model is line-locked** — A549→A549 self R²(mean) **0.977**, but A549→A-427 (genotype twin, Hamming 1) **−0.003**. The encoder/decoder overfit one line's manifold; genotype similarity does not rescue transfer. **Expectation:** strong diagonal, dead off-diagonal → motivates Phase 2.

### Phase 2 — multi-source mutation-aware model
Train **one** model on multiple lines **with** genotype features as conditioning (all source lines seen, so the autoencoder generalizes across manifolds), then test transfer to a different line by **encoding its control cells** (few-shot, not zero-shot). The genotype path lets the model adapt the drug-response function to the target line. This is the deployable "mutation-aware model." Build informed by what the matrix shows (e.g., which line groups transfer).

## Figure set — aligned to PRnet + TranSiGen

### Figure M1 — Cross-line transfer & the mutation hypothesis *(PRnet F2 + our angle)*
- **(a)** schematic: train on line X → predict line Y's drug→expression; mutation vector as the bridge.
- **(b)** **N×N transfer heatmap** — R²(mean) of model_X on line_Y; rows/cols ordered by genotype k-means cluster. Diagonal (in-line) vs off-diagonal (transfer).
- **(c)** **transfer R² vs genotype Hamming distance** (scatter + trend) — the mutation-aware test: do similar genotypes transfer better?
- **(d)** in-line vs cross-line R² distributions — the transfer gap.

### Figure M2 — Metrics & representation *(PRnet F2 + TranSiGen F2c/F3)*
- **(a)** **Pearson-of-logFC + R²** per line ("in cov_compounds" framing), Phase-2 model.
- **(b)** ablation: transfer **with vs without** mutation features (and optionally MoLFormer vs Morgan = KPGT-vs-ECFP4 analog).
- **(c)** **ΔX latent UMAP/t-SNE** (true vs predicted), colored by cell line and by genotype cluster.

### Figure M3 — Gene-program interpretation *(PRnet F3)*
- **(a)** predicted-vs-true **logFC heatmap** (genes × lines) for one drug (e.g. an HDAC-i present across lines).
- **(b)** top-5 up/down **DEG violins** across lines (predicted vs true).
- **(c)** **GSEA/KEGG** enrichment of predicted vs true DEGs.

### Figure M4 — Genotype-specific in-silico screen *(PRnet F4 + TranSiGen F6, our cs1/cs4)*
- **(a)** per-line **drug leaderboard** by predicted effect (genotype-specific ranking).
- **(b)** **differential** prediction — drugs predicted more effective in KRAS+STK11 A549 vs other genotypes.

## What we adopt vs cannot match
- **Adopt:** transfer benchmark across lines (PCC/R²/logFC), genotype-distance analysis (our novelty), latent viz, gene-program heatmap/violin/GSEA, genotype-specific in-silico screen.
- **Cannot match:** wet-lab validation (both papers), drug-sensitivity labels — no labelled data.

## Build order & dependencies
1. **Phase 1 matrix** (`run_transfer_matrix.py`) → **Figure M1** (a–d). DONE.
2. **All-target few-shot CV** (`run_tahoe15_fewshot_cv.py`) → **Figure M2 / main `sec2_tahoe_genotype`**. DONE.
3. **All-target few-shot CV** (`run_tahoe15_fewshot_cv.py`) → main Figure 3 (`sec2_tahoe_genotype`). DONE.
4. **Response-landscape representation** (`run_M3_latent.py`) → **Figure M3**. DONE.
5. Fold results into `TAHOE_RESULTS_PACK.md` and the combined `PAPER_FIGURES_PLAN.md`. DONE for the Tahoe results pack; paper-figure assembly remains optional.

## Status
- **Phase 1 matrix: DONE** → `results/transfer_matrix.csv`, `sec2_supp_transfer_matrix` (+caption). Single-source models line-locked; effect doesn't transfer; genotype-similarity hypothesis **rejected** (ρ=−0.11, n.s.).
- **All-target few-shot CV: DONE** → `results/tahoe15_fewshot_cv.csv`, `sec2_supp_fewshot_mutation`, `sec2_tahoe_genotype` (+captions). Mutation-aware beats free embedding on **58.2%** of 1,460 paired comparisons.
- **All-target few-shot CV: DONE** → `results/tahoe15_fewshot_cv.csv`, `sec2_tahoe_genotype` (+caption). Across 14 evaluable targets, 2,920 model-condition rows form 1,460 paired target-drug comparisons; mutation-aware wins 58.2% of pairs (median Δ R²_logFC = 0.15). Absolute effect transfer remains weak overall, and benefit is line-specific.
- **Figure M3 (ΔX latent UMAP): DONE** → `results/m3_deltaX.npz`, `fig_M3_response_landscape` (+caption). Predictions preserve target-line structure (82% nearest-true-neighbor line recovery vs 7% chance).
- **M4 (gene-program/screen): SKIPPED** — effect accuracy too low on the cross-line model (would be misleading); the literature-aligned gene-program + in-silico-screen figures already exist for the in-line sci-Plex A549 model (`fig_cs1–cs4`, `fig3_eval_latent`).

### Decisions log
- Single-source transfer (literal "train on one line, test on another") fails for drug *effects* → pivoted to few-shot multi-source as the working realization.
- Mutation-awareness helps only in the few-shot regime (target's basal manifold must be modeled first).
