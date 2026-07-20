# sec1_supp_split_benchmark — split benchmark (R² + Pearson logFC)

**Stem:** `sec1_supp_split_benchmark`

## Panels

- **A:** Per-condition R² logFC (top-20 DEG) across train, valid, and OOD splits.
- **B:** In-compounds aggregation — median R² logFC per drug, then distribution by split.
- **C:** Pearson correlation of logFC vectors (top-20 DEG) from Phase-C checkpoint predictions.

## Data

- `madrix/results/metrics.csv`
- `madrix/results/sciplex_per_condition_metrics.csv` (from `python madrix/build_sciplex_prediction_cache.py`)

## Build

```bash
python -m figures.supplementary.sec1_supp_split_benchmark
```
