# sec1_sciplex_chemistry — Panel F: MoLFormer vs Morgan ablation

**File:** `F_molformer_vs_morgan.pdf`
**Act:** Chemistry (sci-Plex A549)

## What this panel shows
Bar chart of OOD median R² logFC for MoLFormer (150 ep) vs Morgan fingerprints (25 ep).

## Why this visualization
Tests whether transformer structure embeddings outperform circular fingerprints on unseen drugs.

## Key numbers
- MoLFormer **0.560**
- Morgan **0.536**

## Biological meaning
MoLFormer modestly exceeds Morgan on OOD median; epoch counts were not matched.

## Provenance
`madrix/figures/panels_v2/sec1/panel_f_molformer_vs_morgan.py`
