# Data exploration — sci-Plex 3 + Tahoe-100M

Reproducible Cell-style exploration figures for the two in-scope datasets. All figures built from source data via scripts in `cpa_training/`.

## Datasets

| | sci-Plex 3 (A549) | Tahoe-100M (lung) |
|---|---|---|
| cells | 243,373 | 40,707 |
| genes (HVG) | 5,000 | 5,000 |
| cell lines | 1 (A549) | 15 lung lines |
| drugs | 188 | 379 |
| doses | 5 | 1 (constant) |
| controls | 5,857 | 516 |
| axis | **chemical** (OOD-drug, dose) | **genotypic** (cross-line, mutation) |
| mutation panel | A549 only (KRAS·STK11·CDKN2A·CDKN2B·SMARCA4) | 30-gene driver panel, 15 variable |

(See `dataset_summary.csv`.)

## Figures

| Figure | Content | Script |
|---|---|---|
| **E1** `fig_E1_mutation_oncoprint` | driver-mutation oncoprint (Tahoe-15) + A549 anchor | `plot_E1_mutation_status.py` |
| **E2** `fig_E2_drug_characterization` | MOA distributions + MW + chemical space | `plot_E2_drug_functions.py` |
| **E3** `fig_E3_expression_umap` | cell counts + expression UMAPs (sci-Plex by MOA/dose, Tahoe by line/cluster) | `plot_E3_expression_cells.py` |

Each has `.pdf` + `.png` + `.tiff` + `_caption.md`. Built with Cell Press style (`cell_figure_style.py`).

## Build

```bash
python cpa_training/build_data_exploration_figures.py
# or individually:
python cpa_training/plot_E1_mutation_status.py --outdir datasets/exploration
python cpa_training/plot_E2_drug_functions.py --outdir datasets/exploration
python cpa_training/plot_E3_expression_cells.py --outdir datasets/exploration   # ~5 min (UMAP)
```

## Key takeaways

- **Mutation status (E1):** TP53 and KRAS most recurrent (12/15 lines); A549 = sci-Plex anchor with KRAS·STK11·CDKN2A·CDKN2B·SMARCA4.
- **Drug functions (E2):** sci-Plex 3 = focused epigenetic/kinase library (100% MOA coverage); Tahoe = broad diverse library (47.7% MOA coverage, 197 unclear). Both Lipinski-compliant.
- **Cells & expression (E3):** sci-Plex = dose-driven within-line structure; Tahoe = line-identity-dominated transcriptome; genotype clusters don't collapse to single expression neighborhoods.

## Related

- Modeling evaluation figures: [`../../cpa_training/results/figures/`](../../cpa_training/results/figures/) (`RESULTS_INDEX.md`)
- Final project report: [`../../cpa_training/PROJECT_REPORT.md`](../../cpa_training/PROJECT_REPORT.md)
