# Datasets (local only)

Large AnnData and drug-feature files live here and are **gitignored**.
Do not commit `.h5ad`, checkpoints, or embedding caches.

## Expected local files (exploration + MADRIX training)

| Path | Used by |
|---|---|
| `sciplex3_a549_cpa.h5ad` | sci-Plex 3 A549 CPA-ready; exploration E3 + training |
| `tahoe_lung_full.h5ad` | Tahoe-100M lung (15 lines); exploration E1/E3/E3b + training |
| `drug_features/drug_table.parquet` | MOA annotations; exploration E2 |
| `drug_features/molformer_embeddings.npy` | MoLFormer drug embeddings (optional locally) |

## Optional / related

| Path | Notes |
|---|---|
| `SrivatsanTrapnell2020_sciplex3.h5ad` | Full sci-Plex 3 raw download |
| `sciplex3_a549_tahoe5000_cpa.h5ad` | Shared 5k-gene sci-Plex panel |
| `tissue_maynard/*.h5ad` | Maynard 2020 tissue application |

## Reproduce exploration figures

With the files above present:

```bash
python exploration/build_all.py
```

See [`../exploration/README.md`](../exploration/README.md).
