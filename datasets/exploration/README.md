# Data exploration — sci-Plex 3 + Tahoe-100M

> **Status note (2026-07-13).** Story-critical figures live in [`primary/`](primary/).
> Reproduction code lives in [`../../exploration/`](../../exploration/).

Reproducible Nature-layout exploration figures for the two in-scope datasets.

## Datasets

| | sci-Plex 3 (A549) | Tahoe-100M (lung) |
|---|---|---|
| cells | 243,373 | 40,707 |
| genes (HVG) | 5,000 | 5,000 |
| cell lines | 1 (A549) | 15 lung lines |
| drugs | 188 | 379 |
| doses | 5 | 6 parsed values (0, 0.05, 0.275, 0.5, 2.525, 5 uM) |
| controls | 5,857 | 516 |
| axis | **chemical** (OOD-drug, dose) | **genotypic** (cross-line, mutation) |
| mutation panel | A549 only (KRAS·STK11·CDKN2A·CDKN2B·SMARCA4) | 30-gene driver panel, 15 variable |

(See `dataset_summary.csv`.)

## Primary figures (`primary/`)

| Figure | Stem | Size | Question answered |
|---|---|---|---|
| **E1** | `fig_E1_mutation_oncoprint` | full 183×78 mm | Mutation ground truth — why lines are not interchangeable |
| **E2a** | `fig_E2_sciplex_moa` | half 89 mm | Focused epigenetic/kinase library (sci-Plex) |
| **E2b** | `fig_E2_tahoe_moa` | half 89 mm | Broader Tahoe pharmacology |
| **E3** | `fig_E3_joint_response_mutation_umap` | full 183×78 mm | Tahoe + sci-Plex 24h joint mutation-context response UMAP |
| **E3b** | `fig_E3_tahoe_mutation_context_umap` | full 183×78 mm | Expression is line/mutation islands → need genotype conditioning |

Each stem has `.pdf` + `.png` + `.tiff` + `_caption.md`.

## Reproduce

```bash
# from repo root
python exploration/build_all.py
```

See [`../../exploration/README.md`](../../exploration/README.md) for options, data paths, and deps.
Legacy alias (same entry point):

```bash
python madrix/build_data_exploration_figures.py
```

## Key takeaways

- **E1:** TP53 and KRAS most recurrent (12/15 lines); Tahoe includes A549, the sci-Plex genotype.
- **E2:** sci-Plex = focused chemical library; Tahoe = broad diverse library.
- **E3:** Joint response UMAP overlays sci-Plex A549 on Tahoe line islands; genotype still dominates.
- **E3b:** Tahoe expression space is mutation-partitioned before perturbation.

## Related

- Modeling evaluation figures: [`../../madrix/results/figures/`](../../madrix/results/figures/) (`RESULTS_INDEX.md`)
- Final project report: [`../../madrix/PROJECT_REPORT.md`](../../madrix/PROJECT_REPORT.md)
