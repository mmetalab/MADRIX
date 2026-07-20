# sec1_supp_pathway_enrichment — Givinostat OOD gene programs

**Stem:** `sec1_supp_pathway_enrichment`

## Panels

- **A:** Top up-regulated genes — true vs predicted logFC for Givinostat @ 10 µM (OOD HDAC exemplar).
- **B:** Hallmark over-representation (-log10 p) for true vs predicted up-gene sets (top-50 DEG universe).

## Data

- Phase-C checkpoint predictions (`lightning_logs/sciplex3_a549_molformer/`)
- `madrix/results/sciplex_givinostat_logfc.npz`

## Build

```bash
python madrix/build_sciplex_prediction_cache.py
python -m figures.supplementary.sec1_supp_pathway_enrichment
```
