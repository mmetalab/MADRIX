# Canonical Figures_MADRIX results — Figure 5

`Figure5_generation.ipynb` regenerates the eight standalone single-cell biology panels corresponding to `../Figures_MADRIX/Figure5.pdf`. `tutorial_Figure5_generation.ipynb` explains that pipeline from the Maynard and GDC caches through each plotting helper, with a comment on every executable line.

| Panel | Content | Cached input |
|---|---|---|
| A-C | EGFR/osimertinib cohort UMAPs | `figure_inputs/maynard_osi_embeddings_coords.csv.gz` (5,923 cells) |
| D | Cell-type DEG bubble plot | `figure_inputs/maynard_osi_celltype_top20.csv` |
| E | MADRIX-predicted versus observed response | `figure_inputs/maynard_osi_pred_vs_obs.csv.gz` |
| F-H | PTN, DIAPH3, and VCAN survival | `figure_inputs/gdc_expression_survival_cases.csv.gz` |

The notebook validates TH226 coverage, the prediction/observation Pearson statistic, expression cohorts, and survival statistics. It writes matched PDF/PNG pairs only to `figures/Figure5/panels/` and does not preprocess H5AD data or call the network.

The supported boundary is the committed processed input tables above. They preserve the Maynard osimertinib embedding/DEG/prediction summaries and compact GDC survival cohorts without retaining superseded raw-analysis plotting branches.
