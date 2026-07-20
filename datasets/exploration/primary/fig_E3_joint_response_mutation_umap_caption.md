# Figure E3 — Joint Tahoe + sci-Plex response UMAP by mutation context

**Files:** `fig_E3_joint_response_mutation_umap.pdf` / `.png` / `.tiff`
**Style:** Nature double-column / full page (183 mm × 78 mm; Arial 7 pt; Okabe–Ito mutation palette)
**Data:** `datasets/tahoe_lung_full.h5ad`, `datasets/sciplex3_a549_cpa.h5ad` (24 h, dose-pooled)
**Story beat:** Genotype-organized response space with sci-Plex A549 anchor overlaid

## Caption
**Joint drug-response UMAP: Tahoe-100M (15 lines) + sci-Plex 3 A549 (24 h).**
Each point is a pseudobulk treated−control Δ vector embedded in one shared UMAP on aligned genes. **Color** = KRAS/STK11/TP53 mutation context (same palette as E3b); **black ring** = sci-Plex A549 points. Tahoe uses DMSO subtraction; sci-Plex uses time-matched controls at 24 h with doses pooled per drug. Line labels use leader lines. Genotype-separated islands remain after control subtraction; sci-Plex A549 (KRAS/STK11) lands in the shared embedding for cross-dataset comparison.

## Provenance
`exploration/plot_E3_response_umap.py` (`joint_mutation_response_table`). Pipeline: shared-gene alignment → top-2000 response-variance genes → scale → PCA(35) → neighbors(45) → UMAP(`min_dist=0.12`, `spread=0.85`) → moderate line compaction (`outer_scale=0.32`, `inner_scale=0.58`).
