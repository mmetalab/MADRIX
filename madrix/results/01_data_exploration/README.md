# Canonical Figures_MADRIX results — Figure 2

`Figure2_generation.ipynb` regenerates the four standalone data-exploration panels corresponding to `../Figures_MADRIX/Figure2.pdf`. `tutorial_Figure2_generation.ipynb` explains that pipeline from the exploration scripts through the frozen caches to each plotting helper, with a comment on every executable line.

| Panel | Content | Cached input |
|---|---|---|
| A | Tahoe-15 driver-gene mutation oncoprint | `figure_inputs/mutation_oncoprint.csv` (15 lines) |
| B | Tahoe mutation-context UMAP | `figure_inputs/tahoe_expression_umap.csv.gz` (40,707 cells) |
| C | Tahoe-100M drug MOA counts | `figure_inputs/drug_moa_counts.csv` |
| D | sci-Plex 3 drug MOA counts | `figure_inputs/drug_moa_counts.csv` |

The cached UMAP coordinates are the one-time processed boundary; the notebook does not load `tahoe_lung_full.h5ad` or recompute UMAP. Outputs are written only to `figures/Figure2/panels/` as matched PDF/PNG pairs.

Upstream sources: `exploration/plot_E1_mutation_status.py`, `exploration/plot_E2_drug_functions.py`, and `exploration/plot_E3_expression_cells.py`.
