# Figure E3 — Cells & gene expression visualization

**Files:** `fig_E3_expression_umap.pdf` / `.png` / `.tiff`
**Style:** Cell Press (Arial, 300 dpi, panel labels)
**Data:** `datasets/sciplex3_a549_cpa.h5ad` (45k subsample for UMAP), `datasets/tahoe_lung_full.h5ad` (full 40,707 cells)

## Caption
**Cell counts and expression UMAPs for sci-Plex 3 A549 and Tahoe-15 lung lines.**
(**A**) Cell counts: sci-Plex 3 by MOA (top 10) and Tahoe by cell line (15 lines).
(**B**) sci-Plex 3 A549 UMAP by MOA — single genotype, cells colored by drug pathway (Epigenetic, Cell cycle, JAK/STAT, Tyrosine kinase, DNA damage…).
(**C**) sci-Plex 3 A549 UMAP by dose — high-dose cells drive the outlier arm; dose is the dominant within-line axis.
(**D**) Tahoe lung UMAP by cell line (numbered 1–15) with mutation status in the legend — lines form distinct clusters; line identity dominates the transcriptome.
(**E**) Tahoe lung UMAP by genotype cluster (k-means(5)) — clusters occupy distinct regions but a single genotype cluster spans multiple line-clusters.

## Key observations
- **sci-Plex 3** = within-A549 chemical/dose structure; the distinct right-hand arm is driven by strong epigenetic/cell-cycle perturbations at high dose.
- **Tahoe** = strong cell-line/genotype structure where line identity dominates expression; genotype clusters do not collapse to single neighborhoods.
- A549 is the cross-dataset anchor (KRAS·STK11·CDKN2A·CDKN2B·SMARCA4).

## Provenance
`cpa_training/plot_E3_expression_cells.py`. Pipeline: counts → normalize_total(1e4) → log1p → scale → PCA(50) → neighbors(15) → UMAP. sci-Plex subsampled to 45,000 cells (seed 0); Tahoe full.
