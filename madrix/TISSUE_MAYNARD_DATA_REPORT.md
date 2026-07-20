# Maynard 2020 tissue data readiness report

> **Status note (2026-07-07).** This report documents the historical V1 tissue data-readiness path. Current manuscript claims use the Maynard V2 annotation and 7-fold LOPO result package in `madrix/results/tissue_maynard_v2/` and `madrix/results/tissue_maynard_lopo/`. Development smoke outputs from the V1/V2 build-up were removed from the active results tree.

## Source files

- Data archive: `datasets/tissue_maynard/Data_Maynard2020_Lung.tar.gz`
- Metadata archive: `datasets/tissue_maynard/Meta-data_Maynard2020_Lung.tar.gz`
- Extracted raw folder: `datasets/tissue_maynard/raw/`
- Raw AnnData: `datasets/tissue_maynard/maynard2020_3ca_raw.h5ad`
- CPA-ready AnnData: `datasets/tissue_maynard/maynard2020_cpa_ready.h5ad`

## Imported data

- 19,777 cells x 26,577 genes in the raw 3CA count matrix.
- 19,777 cells x 5,000 Tahoe genes in the CPA-ready matrix.
- 2,954 of 5,000 Tahoe genes matched by gene symbol.
- Cell types include 3,184 malignant cells.

## Tissue roles

- TN malignant controls for tissue adaptation: 633 cells.
- Treated malignant validation cells: 2,517 cells.
- Context/QC-only cells: 16,627 cells.

The 3CA metadata exposes `treated_naive` rather than full TN/RD/PD labels. The pipeline maps `naive` to `TN` and treated samples to `TX`; `TX` cells are reserved for validation and never used as training controls.

## Driver labels

- EGFR: 9,280 cells.
- BRAF: 4,782 cells.
- ALK: 3,512 cells.
- Multiple driver hints: 1,825 cells.
- KRAS: 348 cells.
- Unknown: 30 cells.

Driver mutation features are encoded in the Tahoe 30-driver order and stored in `obsm["mutation_features"]`.

## Model dry-run

Default tissue inference grid:

- Tahoe training cells: 37,648.
- Tissue TN control cells: 633.
- Patient/driver/state inference rows: 432.
- Contexts: 22.
- Leakage check: 0 non-TN tissue training cells.

Historical smoke runs were used during development only. Their generated outputs have been removed; use `--dry-run` for a lightweight wiring check, and use the V2/LOPO reports for current evidence.

## Full model command (V2 + LOPO)

```bash
/opt/miniconda3/envs/cpa/bin/python madrix/run_maynard_tissue_v2_model.py
/opt/miniconda3/envs/cpa/bin/python madrix/run_maynard_tissue_lopo_cv.py
```

Expected full outputs:

- `madrix/results/tissue_maynard_v2/`
- `madrix/results/tissue_maynard_lopo/`
- `madrix/results/figures/main/maynard_lopo_tissue_validation.*`
