# Figure E2 — Drug functions: MOA & physicochemical properties

**Files:** `fig_E2_drug_characterization.pdf` / `.png` / `.tiff`
**Style:** Cell Press (Arial, 300 dpi, panel labels)
**Data:** `datasets/drug_features/drug_table.parquet` (normalized MOA + RDKit descriptors)

## Caption
**Compound library characterization for sci-Plex 3 and Tahoe-100M.**
(**A**) sci-Plex 3 top-10 MOA categories (n=187, 100% MOA coverage): histone deacetylation (32), RTK activity (19), JAK kinase (18), Aurora kinase (16) — an epigenetic/kinase-enriched library.
(**B**) Tahoe-100M top-10 MOA categories (n=377, 47.7% coverage; 197 "unclear" omitted): DNA synthesis/repair inhibitors (27), other TK inhibitors (15), COX inhibitors (13), EGFR/ERBB inhibitors (12).
(**C**) Molecular-weight distribution: both libraries center near 300–500 Da; most compounds satisfy Lipinski MW < 500 (dashed line).
(**D**) Chemical space (MW vs cLogP): both occupy drug-like space; Tahoe is broader (more compounds, wider property range).

## Key observations
- sci-Plex 3 = **focused epigenetic/kinase** screen with clean dose ladder; Tahoe = **broad, diverse** library (~2× compounds) but substantial MOA ambiguity.
- Both are drug-like (Lipinski-compliant majority).

## Provenance
`cpa_training/plot_E2_drug_functions.py`. MOA = `moa_norm` (excluding "unclear"); MolWt/cLogP precomputed via RDKit.
