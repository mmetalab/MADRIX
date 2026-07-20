# Dataset download status & TODO

> **Status note (2026-07-07).** This file tracks current local data and deferred downloads. The active IMPACT result package uses sci-Plex 3 A549, Tahoe-100M lung full, and Maynard V2/LOPO; LINCS, combo-sciplex, DepMap full-panel genotypes, and Tahoe-27 are optional/deferred extensions.

Tracks what is on disk versus what still needs downloading for the mutation-aware lung-cancer CPA project. Local root: `datasets/`.

Current authority for modeling scope: `madrix/CURRENT_PROJECT_FRAME.md` and `madrix/results/figures/RESULTS_INDEX.md`.

## Status

| Dataset | What we have locally | Size | State | Next action |
|---|---|---|---|---|
| **sci-Plex 3** | `SrivatsanTrapnell2020_sciplex3.h5ad` raw source + `sciplex3_a549_cpa.h5ad` CPA-ready A549 subset | 2.4 GB + 141 MB | DONE | Chemical/OOD-drug axis is the validated benchmark. |
| **Tahoe-100M** | `tahoe_lung_full.h5ad` (40,707 cells x 5 k HVG, 15 lung lines) + `tahoe_shards/` cached parquet shards | 33 MB + 11 GB | PARTIAL | Tahoe-15 is canonical for current figures/results; 27-line availability remains a background audit. |
| **Maynard 2020 tissue** | `datasets/tissue_maynard/maynard2020_cpa_ready_v2.h5ad` + LOPO result tables | local h5ad + results | DONE | Tissue V2 + 7-fold LOPO validation complete; expand clinical TKI panel later if needed. |
| **DepMap 25Q2** | — | — | NOT DOWNLOADED | **TODO #1** — SNV/CNV tables for richer genotype features. |
| **LINCS L1000** | removed from active working set | — | DEFERRED | Download only if bulk modeling/pretraining becomes active again. |

## TODO — next downloads (priority order)

### Background audit — Tahoe 27-line availability
- **Why:** all current genotype-axis conclusions are limited by 15/27 lung lines. The 12 missing lines are the main possible unlock for `MutationEmbedding`.
- **How:** enumerate the 27 lung lines from Tahoe `cell_line_metadata`; compare to `tahoe_lung_full.h5ad`; query remote metadata/shard coverage for the missing `Cell_ID_Cellosaur` IDs; download only the specific shards that contain those lines if available.
- **Output:** a small report listing present lines, missing lines, remote availability, candidate shard files, and whether a 27-line materialization is feasible.
- **Cost:** unknown until shard mapping is known. Existing cache is 11 GB; avoid another broad `snapshot_download` because it previously hung.

### TODO #1 — DepMap 25Q2 genotype tables
- **Why:** Tahoe bundles only curated driver mutations. Full SNV/CNV panels could improve the genotype representation if line diversity is sufficient.
- **How:** `OmicsSomaticMutations.csv` + `OmicsCNGene.csv` from the DepMap portal, release 25Q2. Join on `Cell_ID_DepMap` where available.

### TODO #2 — LINCS L1000 Level-5 expression *(only if bulk modeling is pursued)*
- **Why:** currently we have only gene/compound metadata. The expression matrix is needed to train a *separate* Gaussian-likelihood CPA on the 978 landmark genes or to use LINCS for drug-encoder pretraining / external validation. Not co-trained with single-cell data.
- **How:** `level5_beta_trt_cp_n720216x12328.gctx` from [CLUE.io](https://clue.io/data) (`s3://macchiato.clue.io/builds/LINCS2020/`). Subset to the 978 landmark genes and the ~8 NSCLC contexts to keep it small.
- **Cost:** ~30 GB full GCTX; far less if sliced to landmark genes / NSCLC lines. Academic-use license.

### TODO #3 *(optional)* — combo-sciplex raw (full-gene)
- Only if combo-sciplex must contribute to a full-gene harmonized matrix; the 5 k-HVG preprocessed version suffices for the combinatorial benchmark. Source: GEO GSE206741.

## Notes
- `datasets/` is git-ignored — none of these large files are committed.
- The currently-downloaded active set (sci-Plex 3 A549, Tahoe-15 lung, and Maynard V2 tissue) is sufficient for the current E1/E2/E3 exploration figures, Cell-style modeling figures, and LOPO tissue validation; the TODO items are for genotype expansion or optional external extensions.
