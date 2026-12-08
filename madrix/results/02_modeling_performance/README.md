# Canonical Figures_MADRIX results — Figure 3

`Figure3_generation.ipynb` regenerates the six standalone model-performance panels corresponding to `../Figures_MADRIX/Figure3.pdf`. `tutorial_Figure3_generation.ipynb` explains that pipeline from the training tables through the frozen caches to each plotting helper, with a comment on every executable line.

| Panel | Content | Cached input |
|---|---|---|
| A | Evaluable-drug counts | `figure_inputs/metrics.csv` |
| B | Few-shot all-gene grouped bars | `figure_inputs/tahoe15_fewshot_cv.csv` |
| C | Free-versus-mutation all-gene slopegraph | `figure_inputs/perline_metrics.csv` |
| D | Few-shot top-20-DEG grouped bars | `figure_inputs/tahoe15_fewshot_cv.csv` |
| E | Free-versus-mutation top-20-DEG slopegraph | `figure_inputs/perline_metrics.csv` |
| F | Cross-line transfer heatmap | `figure_inputs/transfer_matrix.csv` |

The notebook validates the 15-line cohort and headline medians, then writes matched PDF/PNG pairs only to `figures/Figure3/panels/`. It performs no training or checkpoint loading.

Upstream sources: `madrix/scripts/modeling/run_tahoe15_fewshot_cv.py`, `madrix/scripts/modeling/eval_tahoe_perline_parity.py`, and `madrix/scripts/modeling/run_transfer_matrix.py`.
