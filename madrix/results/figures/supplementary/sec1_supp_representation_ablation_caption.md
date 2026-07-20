# sec1_supp_representation_ablation — MoLFormer vs Morgan fingerprints

**Stem:** `sec1_supp_representation_ablation`

## Panels

- **A:** Median OOD R² logFC (top-20 DEG) for MoLFormer vs RDKit-Morgan (2048-d) drug embeddings.
- **B:** Per-drug OOD R² logFC scatter — MoLFormer vs Morgan.

## Data

- `madrix/results/metrics.csv` (MoLFormer / Phase-C)
- `madrix/results/sciplex_morgan_metrics.csv` (from `python madrix/run_sciplex_morgan_ablation.py`)

## Build

```bash
python madrix/run_sciplex_morgan_ablation.py
python -m figures.supplementary.sec1_supp_representation_ablation
```
