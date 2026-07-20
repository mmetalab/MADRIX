# sec1_supp_effect_size — OOD accuracy vs perturbation strength

**Stem:** `sec1_supp_effect_size`

## Panels

- **A:** OOD drugs — R² logFC vs true mean |logFC| (effect magnitude).
- **B:** OOD R² logFC by effect-magnitude tertile (low / mid / high).

## Data

- `madrix/results/metrics.csv`
- `madrix/results/sciplex_ood_screen.csv`

## Build

```bash
python -m figures.supplementary.sec1_supp_effect_size
```
