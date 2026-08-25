# Figure 2 raw-data lineage

This package contains the upstream raw-data analyses corresponding to Figure 2:

| Panel | Script | Local input |
|---|---|---|
| A | `plot_E1_mutation_status.py` | `datasets/tahoe_lung_full.h5ad` |
| B | `plot_E3_expression_cells.py` | `datasets/tahoe_lung_full.h5ad` |
| C-D | `plot_E2_drug_functions.py` | `datasets/drug_features/drug_table.parquet` |

The public, offline reproduction interface is `madrix/results/01_data_exploration/Figure2_generation.ipynb`, which reads compact frozen inputs and does not access H5AD files.

To rerun the upstream analyses with local data:

```bash
python -m exploration.build_all
```

Generated raw-data-lineage exports are written beneath `output/exploration/` and are ignored by Git. The canonical panel pairs remain under `madrix/results/01_data_exploration/figures/Figure2/panels/`.
