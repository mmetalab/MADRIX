# Exploration phase — reproduce primary figures

Independent package to rebuild the CPA project’s **data-exploration** figures
(E1, E2a/b, E3, E3b) for sci-Plex 3 (A549) and Tahoe-100M (15 lung lines).

Figures are written to [`../datasets/exploration/primary/`](../datasets/exploration/primary/)
in Nature layout sizes (full page = 183 mm, half page = 89 mm; Arial 7 pt).

## Layout

```
exploration/
  build_all.py                 # one-command entry point
  plot_E1_mutation_status.py   # E1 oncoprint
  plot_E2_drug_functions.py    # E2a sci-Plex + E2b Tahoe MOA bars
  plot_E3_expression_cells.py  # E3b Tahoe expression UMAP
  plot_E3_response_umap.py     # E3 joint response UMAP
  cell_figure_style.py         # Nature/Cell sizing + export
  exploration_umap_utils.py    # shared UMAP / label helpers
  requirements.txt
```

## Required data (repo-relative)

| Path | Used by |
|---|---|
| `datasets/tahoe_lung_full.h5ad` | E1, E3, E3b, summary |
| `datasets/sciplex3_a549_cpa.h5ad` | E3, summary |
| `datasets/drug_features/drug_table.parquet` | E2a/b |

## Build everything

From the **repo root**:

```bash
python exploration/build_all.py
```

Or from this folder:

```bash
cd exploration
python build_all.py
```

**Notebook (paths + figure gallery):**

```bash
jupyter notebook exploration/visualize_exploration.ipynb
# or: jupyter lab exploration/visualize_exploration.ipynb
```

The notebook lists required dataset paths, shows `dataset_summary.csv`, and displays E1–E3b with captions. Set `REBUILD = True` in the rebuild cell to regenerate figures.
Options:

```bash
python exploration/build_all.py --skip-e1          # skip oncoprint
python exploration/build_all.py --skip-e2          # skip MOA bars
python exploration/build_all.py --skip-e3          # skip both UMAPs
python exploration/build_all.py --outdir PATH      # default: datasets/exploration
```

Individual panels:

```bash
python exploration/plot_E1_mutation_status.py
python exploration/plot_E2_drug_functions.py
python exploration/plot_E3_expression_cells.py   # E3b only (primary)
python exploration/plot_E3_response_umap.py      # E3 joint only (primary)
```

E3 scripts accept `--include-supporting` for extra non-primary UMAP variants.

## Outputs

| Stem | Size | Role |
|---|---|---|
| `fig_E1_mutation_oncoprint` | full (183×78 mm) | Driver mutation matrix across 15 Tahoe lines |
| `fig_E2_sciplex_moa` | half (89 mm) | sci-Plex MOA library |
| `fig_E2_tahoe_moa` | half (89 mm) | Tahoe MOA library |
| `fig_E3_joint_response_mutation_umap` | full (183×78 mm) | Joint Tahoe + sci-Plex 24h response UMAP |
| `fig_E3_tahoe_mutation_context_umap` | full (183×78 mm) | Tahoe expression UMAP by mutation context |

Each stem: `.pdf` + `.png` + `.tiff` (300 dpi) + `_caption.md` in
`datasets/exploration/primary/`. Also refreshes `datasets/exploration/dataset_summary.csv`.

## Dependencies

```bash
pip install -r exploration/requirements.txt
```

Needs a working Scanpy stack (same env used for CPA training is fine).

## Notes

- Canonical code for this phase lives **here**. Thin wrappers under
  `madrix/plot_E*.py` and `madrix/build_data_exploration_figures.py`
  forward to this package so older commands still work.
- Typography: shared `EXPLORATION_FONT_PT = 7` (Nature ≥5 pt at final size).
- E3/E3b recompute UMAPs (seeded); expect minutes on Tahoe (~40k cells).
