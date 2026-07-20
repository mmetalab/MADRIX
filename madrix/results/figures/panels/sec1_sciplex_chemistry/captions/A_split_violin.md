# sec1_sciplex_chemistry — Panel A: OOD split distribution

**File:** `A_split_violin.pdf`
**Act:** Chemistry (sci-Plex A549)

## What this panel shows
Violin + box of per-condition R² logFC (top-20 DEG) across train, valid, and OOD splits.

## Why this visualization
PerturbNet/chemCPA benchmarking: distributions communicate OOD difficulty better than one median bar.

## Key numbers
- OOD median R² logFC = **0.5599**

## Biological meaning
Unseen drugs with strong signatures remain predictable from MoLFormer on fixed A549 background.

## Provenance
`madrix/figures/panels_v2/sec1/panel_a_split_violin.py`
