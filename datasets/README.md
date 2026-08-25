# Local dataset inventory

Everything under `datasets/` is local-only and ignored by Git except this file.
The public Figure 2–5 notebooks use committed compact tables under
`madrix/results/*/figure_inputs/`; none of the large files below is needed for
offline panel regeneration.

## Model and single-cell inputs

| Exact local path | Purpose |
|---|---|
| `tahoe_lung_full.h5ad` | Tahoe Figure 2 lineage and few-shot, per-line, parity, and transfer workflows |
| `sciplex3_a549_cpa.h5ad` | Figure 2 sci-Plex lineage and harmonization fallback |
| `sciplex3_a549_tahoe5000_cpa.h5ad` | Tahoe-gene-space sci-Plex input for Maynard joint modeling |
| `drug_features/drug_table.parquet` | Drug mechanism-of-action annotation for Figure 2 lineage |
| `tissue_maynard/maynard2020_3ca_raw.h5ad` | Prepared Maynard 2020 source data |
| `tissue_maynard/maynard2020_cpa_ready_v2.h5ad` | Annotated V2 Maynard input used by tissue modeling |
| `tissue_maynard/supplements/S0092867420308825_mmc1.xlsx` | Treatment-timepoint and clinical mapping |
| `tissue_maynard/DOWNLOAD_INSTRUCTIONS.md` | Local acquisition notes |

The intermediate `maynard2020_cpa_ready.h5ad` and raw 3CA directory may be
recreated by the retained preparation pipeline but are not part of the final
retained inventory.

## Compact TCGA/GDC inputs

These files support Figure 4 mutation/clinical lineage or the Figure 5
expression-survival lineage:

- `tcga_bronchus_lung/DOWNLOAD_MANIFEST.json`
- `tcga_bronchus_lung/cases.csv`
- `tcga_bronchus_lung/clinical_survival.csv`
- `tcga_bronchus_lung/clinical_survival_full_site.csv`
- `tcga_bronchus_lung/clinical_drugs.csv`
- `tcga_bronchus_lung/clinical_drugs_full_site.csv`
- `tcga_bronchus_lung/mutations_maf_tidy.csv`
- `tcga_bronchus_lung/gdc_mutation_frequency_cgc.json`
- `tcga_bronchus_lung/gdc_therapeutic_agents_facet.json`

The exact three-gene GDC provenance set is retained for each of `PTN`,
`DIAPH3`, and `VCAN`:

- `gdc_bronchus_and_lung_<GENE>_download_manifest.json`
- `gdc_bronchus_and_lung_<GENE>_cases.csv`
- `gdc_bronchus_and_lung_<GENE>_expression_uqfpkm.csv`
- `gdc_bronchus_and_lung_<GENE>_survival.csv`

These 12 gene-specific files are provenance-only. The public Figure 5 notebook
uses the frozen multi-gene case table in its `figure_inputs/` directory. Four
older TCGA/PTN-only duplicates were removed because the GDC primary-site PTN
set above supersedes them.

## Boundaries

- Public/offline figures: compact committed inputs in `madrix/results`.
- Local model retraining: the H5AD and annotation inputs above, plus ignored
  caches in `madrix/cache/` and optional models in `lightning_logs/`.
- Data preparation: the supported `python -m madrix.scripts.data.…` commands
  documented in the root README; their reports default to `output/data_qc/`.

Tahoe, sci-Plex, Maynard, TCGA, and GDC data must be obtained and used under
their original providers' access terms. No local data file should be staged or
uploaded to GitHub.
