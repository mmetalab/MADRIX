# Figure T1 — Tahoe-100M lung subset, dataset overview

**Dataset:** `datasets/tahoe_lung_full.h5ad` — 40,707 cells × 5,000 HVG, 15 lung cancer cell lines, 379 drugs (single dose), 516 DMSO controls, a 30-d driver-mutation vector per line. The genotypic-axis substrate for the mutation-aware experiment.

**Panels.**
- **(a) Cells per lung line** — 13 of 15 lines at the 3,000-cell cap (dotted line); NCI-H2122 (1,028) and NCI-H596 (679) ran short. **A549 (red)** is the held-out line in the experiment.
- **(b) Driver-mutation matrix** — binary genotype (lines × driver genes with ≥1 hit) from Tahoe's bundled `cell_line_metadata`. This 30-d vector (subset shown) is the input to the continuous `MutationEmbedding`. A549 (red) carries KRAS+STK11+KEAP1.
- **(c) Expression UMAP, colored by cell line** — the 15 lines form **distinct, well-separated clusters** in raw expression space. This is the crucial context for the result: **cell-line identity is already strongly encoded in the basal transcriptome**, so an explicit genotype covariate is largely redundant (see T3).
- **(d) Drug coverage** — 379 drugs, median ~19 cells/drug; the long right tail is DMSO controls (516 cells) and a few high-coverage drugs. Per-drug single-cell depth is modest — a power constraint on per-condition logFC.

**Workflow.** `cpa_training/run_rematerialize.py` reprocessed 122 cached Tahoe parquet shards: filter to lung `cell_line_id`s → cap 3,000 cells/line → map gene `token_id`→column (drop sentinel token <3) → `filter_genes(min_cells=10)` + `seurat` HVG (5,000) on a lognorm copy → attach the per-line driver-mutation vector (`obsm['mutation_features']`). UMAP: lognorm → scale → PCA(50) → neighbors(15) → UMAP. Nature rcParams (Arial, despined, 300-dpi PNG + PDF `fonttype=42`).

**Caveat.** 15 of 27 lung lines (the other 12 were not in the sampled shards) and Tahoe `log_dose` is constant (0) in this materialization — the dose axis is untestable here. Both are tracked TODOs.
