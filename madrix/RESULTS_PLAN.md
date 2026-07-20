# Results organization plan — sci-Plex 3 + Tahoe-100M (scope-locked)

> **Status note (2026-07-07).** This is the completed results-organization execution plan. The authoritative current claim ledger is [`RESULTS_VERIFICATION.md`](RESULTS_VERIFICATION.md); the active manuscript figure map is tracked by [`MANUSCRIPT_ASSETS_MANIFEST.json`](MANUSCRIPT_ASSETS_MANIFEST.json) and `results/figures/main/`.

Master plan for organizing all data-exploration and modeling results around the **two datasets we actually model**. Everything else is removed from the working set.

## Scope (locked)
| Dataset | Role | Working file |
|---|---|---|
| **sci-Plex 3 (A549)** | chemical axis (OOD-drug) | `datasets/sciplex3_a549_cpa.h5ad` |
| **Tahoe-100M (lung)** | genotypic axis (cross-line, mutation-aware) | `datasets/tahoe_lung_full.h5ad` |

Out of scope (to remove): sci-Plex 2, combo-sciplex, LINCS L1000.

## Target folder structure
```
datasets/
  sciplex3_a549_cpa.h5ad                 # sci-Plex 3 A549 (CPA-ready)          [keep]
  tahoe_lung_full.h5ad                   # Tahoe lung, 15 lines                 [keep]
  SrivatsanTrapnell2020_sciplex3.h5ad    # raw sci-Plex 3 source                [keep]
  tahoe_shards/                          # raw Tahoe source                     [keep]
  exploration/                           # NEW — clean exploration figs (2 datasets only)
madrix/results/
  figures/                               # modeling evaluation figures (existing)
  *.csv, *.npz                           # metrics
  RESULTS_PLAN.md, TAHOE_RESULTS_PACK.md, ...
```

## A. Data exploration — DONE (only sci-Plex 3 + Tahoe)
Story-critical figures live in `datasets/exploration/primary/`:

- **E1 — Tahoe-15 mutation oncoprint.**
  - 15 lung lines × variable driver genes, binary mutation status only.
  - Rows are hierarchically ordered by mutation status; genes are ordered by mutation similarity with a pathway-aware penalty so related genes stay close.
  - Gene colors encode shared pathway groups instead of many unrelated colors.
- **E2 — Drug MOA distributions.**
  - `fig_E2_sciplex_moa`: sci-Plex 3 annotated MOA bar plot.
  - `fig_E2_tahoe_moa`: Tahoe-100M annotated MOA bar plot.
  - Missing/unclear MOA values and aggregate Other/Unknown categories are excluded from these MOA-only panels.
- **E3 — Chemistry → genotype chain.**
  - `fig_E3_joint_response_mutation_umap`: Tahoe raw response + sci-Plex 24h joint UMAP (mutation context).
  - `fig_E3_tahoe_mutation_context_umap`: expression UMAP by mutation context / cell line.

Each primary figure has Cell Press style (Arial, 300-dpi PNG/TIFF + editable PDF) and a companion `_caption.md`. Supporting UMAP variants are not kept in the active tree.

## B. Modeling evaluation — CONSOLIDATE (existing, keep)
Already in `madrix/results/figures/` (+ captions). Group + index them:
- **sci-Plex 3 (chemical):** `fig1_train_dynamics`, `sec1_supp_eval_accuracy`, `fig3_eval_latent`, `fig_cs1–cs4` (case study), `metrics.csv`.
- **Tahoe per-line / cross-line:** `fig_tahoe_T1_overview`, `sec2_supp_perline`; `perline_ood_drug.csv`.
- **Tahoe cross-line (mutation-aware):** main `sec2_tahoe_genotype`; supplementary/legacy `sec2_supp_transfer_matrix`, `sec2_supp_fewshot_mutation`, `fig_M3_response_landscape`; `tahoe15_fewshot_cv.csv`, `transfer_matrix.csv`, `m3_deltaX.npz`.

## C. Removals — DONE (freed 1.07 GB)
- ✅ **Out-of-scope datasets removed:** `combosciplex_preprocessed.h5ad`, `combo_sciplex_prep_hvg_filtered.h5ad`, `SrivatsanTrapnell2020_sciplex2.h5ad`, `compoundinfo_beta.txt`, `geneinfo_beta.txt`.
- ✅ **Stale exploration removed:** `datasets/expr_features/` (figG/L1/L2/L3/L4) — to be regenerated cleanly for the 2 datasets.
- ⏸ **Kept (user decision):** `datasets/drug_features/` (drug-MoA table + MoLFormer embeddings) — preserved for possible reuse, even though it spans all 5 datasets.
- ✅ **Kept:** both working h5ads + both raw sources (`SrivatsanTrapnell2020_sciplex3.h5ad`, `tahoe_shards/`).

## Build order
1. **Update plan** (this doc). DONE.
2. **Execute removals** (C). DONE; `drug_features/` kept per user decision.
3. **Regenerate exploration** (A). DONE → `datasets/exploration/primary/`.
4. **Index modeling figures** (B). DONE → `madrix/results/figures/RESULTS_INDEX.md`.
5. **Tahoe-15 mutation-aware reports:** DONE → all-line performance, transfer matrix, and all-target few-shot mutation-aware CV (`TAHOE_15LINE_PERFORMANCE_REPORT.md`, `TAHOE_15LINE_CV_REPORT.md`).
