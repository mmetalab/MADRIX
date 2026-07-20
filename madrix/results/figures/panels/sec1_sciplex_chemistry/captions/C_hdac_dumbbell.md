# sec1_sciplex_chemistry — Panel C: HDAC train vs OOD dumbbell

**File:** `C_hdac_dumbbell.pdf`
**Act:** Chemistry (sci-Plex A549)

## What this panel shows
Dumbbell plot: train vs OOD R² logFC for Pracinostat, Dacinostat, Givinostat at 10 µM.

## Why this visualization
Highlights generalization within an MoA family, not just aggregate OOD median.

## Key numbers
- Pracinostat **0.9630**
- Dacinostat **0.9333**
- Givinostat **0.8617**

## Biological meaning
OOD HDAC exemplars retain high logFC R² despite never being seen during training.

## Provenance
`madrix/figures/panels_v2/sec1/panel_c_hdac_dumbbell.py`
