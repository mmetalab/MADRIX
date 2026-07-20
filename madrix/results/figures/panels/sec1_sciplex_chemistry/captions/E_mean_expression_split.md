# sec1_sciplex_chemistry — Panel E: Mean-expression split benchmark

**File:** `E_mean_expression_split.pdf`
**Act:** Chemistry (sci-Plex A549)

## What this panel shows
Boxplot of R² mean post-treatment expression (top-20 DEG) across train, valid, and OOD splits.

## Why this visualization
Separates absolute profile reconstruction from directional Δlog1p performance.

## Key numbers
- OOD median R² mean ≈ **0.978**

## Biological meaning
OOD median R² mean ≈ 0.978 despite negative Δlog1p medians on weak-effect train/valid conditions.

## Provenance
`madrix/figures/panels_v2/sec1/panel_e_mean_expression_split.py`
