# Canonical Figures_MADRIX results — Figure 3

`Figure3_generation.ipynb` regenerates the six standalone model-performance panels corresponding to `../Figures_MADRIX/Figure3.pdf`. Plot helpers are inlined. `tutorial_Figure3_generation.ipynb` explains every executable line.

| Panel | Content | Cached input |
|---|---|---|
| A | Evaluable-drug counts | `figure_inputs/metrics.csv`, `figure_inputs/perline_metrics.csv` |
| B | Few-shot all-gene grouped bars | `figure_inputs/tahoe15_fewshot_cv.csv` |
| C | Free-versus-mutation all-gene slopegraph | `figure_inputs/tahoe15_fewshot_cv.csv` |
| D | Few-shot top-20-DEG grouped bars | `figure_inputs/tahoe15_fewshot_cv.csv` |
| E | Free-versus-mutation top-20-DEG slopegraph | `figure_inputs/tahoe15_fewshot_cv.csv` |
| F | Cross-line transfer heatmap | `figure_inputs/transfer_matrix.csv` |

These caches are frozen chemCPA training and evaluation outputs. The notebook does not retrain models or load checkpoints; `REBUILD_FROM_RAW` has no effect here. Outputs go only to `figures/Figure3/panels/`.
