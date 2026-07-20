# sec2_supp_latent_umap — true vs predicted ΔX landscape

**Stem:** `sec2_supp_latent_umap`

## Panels

- **A:** UMAP of true ΔX vectors for all Tahoe line × drug conditions (`m3_deltaX.npz` trueX).
- **B:** UMAP of predicted ΔX for held-out test lines (mutation few-shot model).

Points colored by cell line. TranSiGen/PRnet-style latent response visualization.

## Data

- `madrix/results/m3_deltaX.npz`

## Build

```bash
python -m figures.supplementary.sec2_supp_latent_umap
```
