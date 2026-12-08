# Canonical Figures_MADRIX results — Figure 2

`Figure2_generation.ipynb` regenerates the four standalone data-exploration panels corresponding to `../Figures_MADRIX/Figure2.pdf`. Helpers and optional rebuild logic are inlined in the notebook. `tutorial_Figure2_generation.ipynb` explains every executable line.

| Panel | Content | Cached input |
|---|---|---|
| A | Tahoe-15 driver-gene mutation oncoprint | `figure_inputs/mutation_oncoprint.csv` (15 lines) |
| B | Tahoe mutation-context UMAP | `figure_inputs/tahoe_expression_umap.csv.gz` (40,707 cells) |
| C | Tahoe-100M drug MOA counts | `figure_inputs/drug_moa_counts.csv` |
| D | sci-Plex 3 drug MOA counts | `figure_inputs/drug_moa_counts.csv` |

Default path reads the committed caches above. With `REBUILD_FROM_RAW = True`, the notebook rebuilds those tables from local `datasets/tahoe_lung_full.h5ad` and `datasets/drug_features/drug_table.parquet` (UMAP coordinates can drift). Outputs are written only to `figures/Figure2/panels/` as matched PDF/PNG pairs.
