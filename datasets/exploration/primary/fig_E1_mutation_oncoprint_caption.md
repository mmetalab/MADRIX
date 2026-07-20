# Figure E1 — Cell-line driver-mutation oncoprint (Tahoe-15 + sci-Plex A549 anchor)

**Files:** `fig_E1_mutation_oncoprint.pdf` / `.png` / `.tiff`
**Style:** Nature double-column / full page (183 mm × 78 mm; Arial 7 pt; panel labels 8 pt)
**Data:** `datasets/tahoe_lung_full.h5ad` `obsm['mutation_features']` (30-gene panel, 15 lines)

## Caption
**Driver-mutation status across 15 Tahoe lung cancer cell lines.**
Oncoprint-style matrix: rows = cell lines ordered by hierarchical mutation similarity; columns = 15 variable driver genes (out of 30), grouped/colored by functional category (RTK/RAS/MAPK, PI3K/PTEN, Cell cycle/TSG, Chromatin, Oxidative/LKB1, Other). Filled cell = mutated; gray = wild-type. **A549** is the line shared with sci-Plex 3 (genotype: KRAS·STK11·CDKN2A·CDKN2B·SMARCA4).

## Key observations
- **TP53 and KRAS** are the most recurrent drivers (12/15 lines each).
- **CDKN2A** (9 lines), **CDKN2B/STK11/SMARCA4** (6 lines each).
- Mutation burden ranges 3–7 drivers per line; NCI-H1573 and NCI-H460 have the highest (7).
- sci-Plex 3 = A549 only → carries the **chemical axis** (one genotype); Tahoe carries the **genotypic axis** (15 genotypes).

## Provenance
`exploration/plot_E1_mutation_status.py`. K-means(5) on the 30-d binary mutation vector.
