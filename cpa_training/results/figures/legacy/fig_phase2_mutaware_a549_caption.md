# Figure Phase 2 — mutation-aware vs baseline on held-out A549 (Tahoe lung)

> **⚠️ SUPERSEDED (thin 500-cell subset).** This is the first, thin-data attempt. The canonical result is `fig_phase2b_continuous_a549` (deeper 3,000-cell data, 3-way baseline/cluster/continuous comparison). Kept for the record.

**Files:** `fig_phase2_mutaware_a549.pdf` / `.png`
**Dataset:** Tahoe-100M lung subset (15 lines, ~6.8k cells incl. augmented DMSO) · **Model:** chemCPA (NB) + MoLFormer · **Held out:** A549 (entire line).

## Caption
**Does conditioning on genotype let chemCPA predict a held-out lung cell line? (Proof-of-concept; underpowered data.)**
Two models trained on the same split with **A549 entirely held out**: a **mutation-aware** model (k-means genotype-cluster covariate) and a **no-genotype baseline**.
(**a**) k-means clusters of the 30-d driver-mutation vectors (A549 → cluster 1, with mates A-427, NCI-H661, SW 1271, SW 900).
(**b**) Per-drug held-out-A549 logFC R²: mutation-aware (y) vs baseline (x). Points **below** the diagonal = genotype conditioning *hurt*.
(**c**) Distribution of held-out-A549 logFC R² per model (y clipped to [−3, 1.15]).

## Detailed workflow
DMSO controls augmented from cached Tahoe shards; genotype clusters via `KMeans(k=5)` on per-line mutation vectors; DEGs per (line, drug) vs DMSO; MoLFormer drug embeddings. Two `cpa.CPA` models — `categorical_covariate_keys=['mutation_cluster']` vs `[]` — trained to convergence (CPU, early stopping). `model.predict` on held-out A549; top-20-DEG R²(mean) and R²(logFC vs A549 control) per drug. Metrics: `results/mutaware_a549.csv`.

## Results (converged)
- **Held-out-line prediction is hard and currently fails on this subset.** Held-out-A549 R²(mean) = 0.20 (baseline) / −0.43 (mutation-aware); R²(logFC) median −8.8 / −18.3 — far below the in-line held-out-*drug* results (sci-Plex A549 R²(mean) ~0.9). The encoder never saw A549, and the subset is thin (~500 cells/line over 214 drugs, ~235 counts/cell, 35 evaluable A549 conditions).
- **The genotype-cluster covariate did not help — it hurt** (panel b: nearly all drugs below the diagonal). A coarse shared cluster embedding biases the held-out line toward its cluster-mates' average profile, which differs from A549, degrading predictions relative to using the cell's own basal encoding alone.

## Interpretation & next steps
This validates the mutation-aware **pipeline** end-to-end but returns a **negative scientific result on underpowered data**. It concretely motivates the deferred work: (1) **fuller Tahoe materialization** (all 27 lines, more cells/line, greater depth — TODO #1) so the encoder can model unseen lines; (2) **continuous per-line mutation-vector conditioning** (cpa-tools fork) instead of coarse k-means clusters; (3) held-out-line cross-validation rather than a single line. Held-out-*line* generalization is a substantially harder problem than held-out-*drug*, and needs both more data and a finer genotype representation.

## Status
**Converged, underpowered proof-of-concept** (15-line subset). Not a final result.

## Provenance
`cpa_training/notebooks/05_mutation_aware.ipynb`. Data: `cpa_training/results/mutaware_a549.csv`.
