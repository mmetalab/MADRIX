# Canonical Figures_MADRIX results

This directory is the supported, offline-ready reproduction boundary for the MADRIX main figures. The reference composites in `Figures_MADRIX/` are unchanged. Each Figure 2-5 section contains a self-contained generation notebook (plot helpers and optional rebuild logic inlined), compact processed inputs, and standalone PDF/PNG panels. Figure 1 remains unchanged and has no generation notebook.

| Section | Reference | Notebook | Tutorial | Panels |
|---|---|---|---|---:|
| `01_data_exploration` | Figure 2 | `Figure2_generation.ipynb` | `tutorial_Figure2_generation.ipynb` | 4 |
| `02_modeling_performance` | Figure 3 | `Figure3_generation.ipynb` | `tutorial_Figure3_generation.ipynb` | 6 |
| `03_clinical_comutation` | Figure 4 | `Figure4_generation.ipynb` | `tutorial_Figure4_generation.ipynb` | 7 |
| `04_scrna_biology` | Figure 5 | `Figure5_generation.ipynb` | `tutorial_Figure5_generation.ipynb` | 8 |

`FIGURE_MANIFEST.json` maps every panel to its notebook, cached inputs, outputs, and any retained upstream source. Empty upstream lists identify panels whose committed processed inputs are the supported provenance boundary. Historical experiments and retired result exports are intentionally excluded from the public release.

Run a notebook from the repository root, for example:

```bash
conda run -n cpa jupyter nbconvert --to notebook --execute --inplace \
  madrix/results/01_data_exploration/Figure2_generation.ipynb
```

By default (`REBUILD_FROM_RAW = False`) the notebooks read committed `figure_inputs/` tables, draw panels with inlined helpers, and overwrite only their own `figures/FigureN/panels/` directory. They do not use the network or retrain models. Set `REBUILD_FROM_RAW = True` in Figures 2, 4, and 5 to rebuild supported tables from local `datasets/` when those files are present; Figure 3 and other training-derived caches stay frozen. Each `tutorial_FigureN_generation.ipynb` is the line-by-line explanation of the matching runner.
