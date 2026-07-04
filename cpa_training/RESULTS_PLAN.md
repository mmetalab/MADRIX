# Results organization plan — sci-Plex 3 + Tahoe-100M (scope-locked)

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
cpa_training/results/
  figures/                               # modeling evaluation figures (existing)
  *.csv, *.npz                           # metrics
  RESULTS_PLAN.md, TAHOE_RESULTS_PACK.md, ...
```

## A. Data exploration — DONE (only sci-Plex 3 + Tahoe)
Clean, consistent figures have been regenerated into `datasets/exploration/`:

- **E1 — Cell-line & gene-mutation matrix.**
  - *Tahoe:* 15 lung lines × driver-mutation panel (binary heatmap), genotype k-means clusters annotated, A549 highlighted.
  - *sci-Plex 3:* A549 is a single genotype (KRAS·STK11·CDKN2A·CDKN2B·SMARCA4) — show its driver profile + note single-line limitation.
- **E2 — UMAP per dataset.**
  - *sci-Plex 3 A549:* expression UMAP colored by (i) drug pathway/MoA, (ii) dose — the chemical/dose structure.
  - *Tahoe lung:* expression UMAP colored by (i) cell line, (ii) genotype cluster — the genotypic structure.
- **E3 — Dataset summary comparison.** One panel/table: cells, lines, drugs, doses, genes, controls for the two datasets side by side.

Each figure: Nature rcParams (Arial, 300-dpi PNG + editable PDF) + companion `_caption.md`.

## B. Modeling evaluation — CONSOLIDATE (existing, keep)
Already in `cpa_training/results/figures/` (+ captions). Group + index them:
- **sci-Plex 3 (chemical):** `fig1_train_dynamics`, `fig2_eval_accuracy`, `fig3_eval_latent`, `fig_cs1–cs4` (case study), `metrics.csv`.
- **Tahoe held-out-line / per-line:** `fig_tahoe_T1_overview`, `fig_tahoe_T2_training`, `fig_phase2b_continuous_a549`, `fig_tahoe_T3_perline`; `phase2b_a549.csv`, `perline_ood_drug.csv`.
- **Tahoe cross-line (mutation-aware):** `fig_M1_transfer_matrix`, `fig_M2_fewshot_mutation`, `fig_M3_response_landscape`; `transfer_matrix.csv`, `phase2_fewshot.csv`, `m3_deltaX.npz`.
- `fig_phase2_mutaware_a549` → superseded (keep flagged or archive).

## C. Removals — DONE (freed 1.07 GB)
- ✅ **Out-of-scope datasets removed:** `combosciplex_preprocessed.h5ad`, `combo_sciplex_prep_hvg_filtered.h5ad`, `SrivatsanTrapnell2020_sciplex2.h5ad`, `compoundinfo_beta.txt`, `geneinfo_beta.txt`.
- ✅ **Stale exploration removed:** `datasets/expr_features/` (figG/L1/L2/L3/L4) — to be regenerated cleanly for the 2 datasets.
- ⏸ **Kept (user decision):** `datasets/drug_features/` (drug-MoA table + MoLFormer embeddings) — preserved for possible reuse, even though it spans all 5 datasets.
- ✅ **Kept:** both working h5ads + both raw sources (`SrivatsanTrapnell2020_sciplex3.h5ad`, `tahoe_shards/`).

## Build order
1. **Update plan** (this doc). DONE.
2. **Execute removals** (C). DONE; `drug_features/` kept per user decision.
3. **Regenerate exploration** (A). DONE → `datasets/exploration/`.
4. **Index modeling figures** (B). DONE → `cpa_training/results/figures/RESULTS_INDEX.md`.
5. **Next:** Tahoe-15 mutation-aware development report: all-line performance, all-target transfer, and few-shot mutation-aware cross-validation.
