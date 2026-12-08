# Canonical Figures_MADRIX results — Figure 5

`Figure5_generation.ipynb` regenerates the eight standalone single-cell biology panels corresponding to `../Figures_MADRIX/Figure5.pdf`. Helpers are inlined. `tutorial_Figure5_generation.ipynb` explains every executable line.

| Panel | Content | Cached input |
|---|---|---|
| A-C | EGFR/osimertinib cohort UMAPs | `figure_inputs/maynard_osi_embeddings_coords.csv.gz` (5,923 cells) |
| D | Cell-type DEG bubble plot | `figure_inputs/maynard_osi_celltype_top20.csv` |
| E | MADRIX-predicted versus observed response | `figure_inputs/maynard_osi_pred_vs_obs.csv.gz` |
| F-H | PTN, DIAPH3, and VCAN survival | `figure_inputs/gdc_expression_survival_cases.csv.gz` |

Default path reads the committed caches. With `REBUILD_FROM_RAW = True`, panels A–D and F–H rebuild from local Maynard/GDC files under `datasets/` (UMAP coordinates can drift). Panel E always uses the frozen pred-vs-obs table. Outputs go only to `figures/Figure5/panels/`.
