# Figure E3b — Tahoe-100M expression UMAP by mutation context

**Files:** `fig_E3_tahoe_mutation_context_umap.pdf` / `.png` / `.tiff`
**Style:** Nature double-column / full page (183 mm × 78 mm; Arial 7 pt; Okabe–Ito mutation palette)
**Data:** `datasets/tahoe_lung_full.h5ad` (full 40,707 cells)
**Story beat:** Why genotype conditioning is needed

## Caption
**Tahoe-100M lung expression UMAP colored by KRAS/STK11/TP53 mutation context.**
Cells form line-level islands; labels sit outside centroids with leader lines (line name + driver burden). Expression space is dominated by heterogeneous cell-line / driver backgrounds — motivating mutation-aware perturbation modeling rather than chemistry alone.

## Provenance
`exploration/plot_E3_expression_cells.py`. Pipeline: counts → normalize_total(1e4) → log1p → scale → PCA(50) → neighbors(30) → UMAP(`min_dist=0.35`, `spread=1.5`). Mutation context from `obsm['mutation_features']`. No batch correction across lines (line separation is the claim).
