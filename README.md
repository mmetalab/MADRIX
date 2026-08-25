# MADRIX

**Mutational-Aware Drug Response Inference for transcriptomic eXpression**

MADRIX extends the compositional perturbation autoencoder (CPA) with a
mutation-derived context embedding. This publication repository contains the
supported model implementation and the complete offline reproduction surface
for manuscript Figures 1–5. Historical experiments and generated training
artifacts are intentionally excluded.

## Installation and public API

The supported Python range is 3.9–3.10, as declared in `pyproject.toml`. The
release was validated in the `cpa` Conda environment with Python 3.9. Install
the repository through Poetry's build metadata; no `setup.py` is required.

```bash
conda activate cpa
python -m pip install -e . --no-deps
python -m pip install -r madrix/requirements_extra.txt
```

The stable import surface is:

```python
import cpa
from madrix import MutationEmbedding, ordered_mutation_matrix
```

MADRIX does not change CPA's default save behavior for external callers. Its
own commands disable implicit saving unless a model-save option is selected.

## Repository and generated-file layout

| Path | Contract |
|---|---|
| `cpa/` | Vendored upstream CPA package; preserves `import cpa` |
| `madrix/scripts/modeling/` | Tahoe and Maynard training/evaluation commands |
| `madrix/scripts/data/` | Essential local-data download and preparation commands |
| `madrix/scripts/common/` | Mutation embedding, metrics, plotting, and shared paths |
| `madrix/scripts/figures/` | Editable Figure 1 architecture source |
| `madrix/scripts/maintenance/` | Canonical validator and GitHub release preflight |
| `exploration/` | Raw-data lineage for Figure 2 |
| `madrix/results/` | Only public results: references, notebooks, compact inputs, and 25 panel pairs |
| `datasets/` | Required local inputs; ignored except for its inventory README |
| `output/modeling/` | Ignored raw metrics and modeling reports |
| `output/data_qc/` | Ignored data-preparation and annotation reports |
| `madrix/cache/` | Ignored embeddings and reusable metric caches |
| `lightning_logs/` | Ignored explicit checkpoints and model exports |

Only the four canonical notebooks may write beneath `madrix/results`. Their
processed inputs are the supported public reproduction boundary; upstream
training and large-H5AD preprocessing are not required to rebuild the panels.

## Reproduce Figures 1–5

Figure 1 is retained as the canonical architecture reference and has no
notebook. Its editable source writes to ignored `output/figure1/`:

```bash
python -m madrix.scripts.figures.plot_fig1_architecture
```

Figures 2–5 run offline from committed compact inputs. Each command overwrites
only its own PDF/PNG panel directory.

```bash
conda run -n cpa jupyter nbconvert --to notebook --execute --inplace \
  madrix/results/01_data_exploration/Figure2_generation.ipynb
conda run -n cpa jupyter nbconvert --to notebook --execute --inplace \
  madrix/results/02_modeling_performance/Figure3_generation.ipynb
conda run -n cpa jupyter nbconvert --to notebook --execute --inplace \
  madrix/results/03_clinical_comutation/Figure4_generation.ipynb
conda run -n cpa jupyter nbconvert --to notebook --execute --inplace \
  madrix/results/04_scrna_biology/Figure5_generation.ipynb
conda run -n cpa python -m madrix.scripts.maintenance.validate_figures_madrix_results
```

The [figure manifest](madrix/results/FIGURE_MANIFEST.json) maps all 25 panels to
their notebook, compact inputs, outputs, and retained upstream source. Section
details live in the [results index](madrix/results/README.md).

## Supported modeling commands

All commands are import-safe and expose complete options through `--help`.

| Command | Main local input | Default generated location |
|---|---|---|
| `python -m madrix.scripts.modeling.run_tahoe15_fewshot_cv` | `datasets/tahoe_lung_full.h5ad` | `output/modeling/tahoe15_fewshot_cv.csv`; cache in `madrix/cache/` |
| `python -m madrix.scripts.modeling.run_perline` | `datasets/tahoe_lung_full.h5ad` | `output/modeling/perline/`; explicit models in `lightning_logs/` |
| `python -m madrix.scripts.modeling.eval_tahoe_perline_parity` | Tahoe data and per-line checkpoints | `output/modeling/perline/`; metric cache in `madrix/cache/` |
| `python -m madrix.scripts.modeling.run_transfer_matrix` | `datasets/tahoe_lung_full.h5ad` | `output/modeling/transfer_matrix.csv`; no model saving |
| `python -m madrix.scripts.modeling.run_maynard_tissue_v2_model` | Maynard V2, Tahoe, sci-Plex | `output/modeling/maynard_tissue_v2/`; model only with `--save-model` |
| `python -m madrix.scripts.modeling.run_maynard_tissue_lopo_cv` | Maynard V2 and joint-model inputs | `output/modeling/maynard_tissue_lopo/` |

Use `--smoke` for bounded validation where supported. `run_perline` also keeps
the `SMOKE` and `PERLINE_ONLY` environment aliases; `run_transfer_matrix` keeps
`SMOKE` and `TRANSFER_LINES`. MoLFormer downloads are disabled by default in
the modeling process environment, so a complete local cache is recommended.

## Supported data-provisioning commands

The nine retained tools are deliberately narrow:

```bash
python -m madrix.scripts.data.download_maynard_3ca --help
python -m madrix.scripts.data.prepare_maynard_tissue --help
python -m madrix.scripts.data.make_maynard_cpa_ready --help
python -m madrix.scripts.data.annotate_maynard_v2 --help
python -m madrix.scripts.data.ingest_maynard_treatment_timepoints --help
python -m madrix.scripts.data.prepare_sciplex3_tahoe5000 --help
python -m madrix.scripts.data.download_tcga_bronchus_lung --help
python -m madrix.scripts.data.download_tcga_lung_gene_expression --help
python -m madrix.scripts.data.download_gdc_primary_site_gene_expression --help
```

Data files stay under ignored `datasets/`; QC reports go to
`output/data_qc/`. The exact retained local inventory and provenance-only files
are listed in [datasets/README.md](datasets/README.md).

## Validation and GitHub publication

```bash
python -m compileall -q cpa madrix exploration tests
conda run -n cpa pytest -q
conda run -n cpa python -m madrix.scripts.maintenance.validate_figures_madrix_results
conda run -n cpa python -m madrix.scripts.maintenance.check_public_release
python -m build
python -m pip check
```

The preflight rejects root-level CPA outputs, numbered duplicates, stale result
paths, broken local documentation links, caches, dataset leakage, loose scripts,
and Git-visible files above 10 MiB. Follow the
[release checklist](docs/GITHUB_RELEASE_CHECKLIST.md) only after every check
passes. This cleanup does not stage, commit, push, rewrite history, or use Git
LFS.

## Citation and license

MADRIX vendors and adapts CPA. See [upstream CPA provenance and citation](docs/upstream_cpa.md)
before publishing derived work. MADRIX is distributed under the repository's
[MIT license](LICENSE); the upstream CPA source provenance and license should
also be respected.
