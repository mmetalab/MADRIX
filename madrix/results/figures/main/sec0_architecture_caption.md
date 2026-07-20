# Figure 1 — mutation-aware chemCPA overview

**Files:** `sec0_architecture.pdf` / `.png` / `.tiff`
**Section:** §0 Overview · **Order:** Figure 1 of 6
**Model:** chemCPA (NB decoder) + MoLFormer drug embeddings + MutationEmbedding

## Caption
**Mutation-aware compositional perturbation autoencoder for lung cancer drug response.**
(**A**) Three training data axes: sci-Plex 3 A549 chemical perturbation (243,373 cells, 5,000 HVGs), Tahoe lung cell-line compendium (40,707 cells, 15 lines), and Maynard 2020 patient tumor scRNA-seq (19,777 cells, 633 treatment-naïve malignant controls across 7 patients).
(**B**) Model architecture: basal count encoder → latent *z*; MoLFormer SMILES+dose conditioning; mutation/context embedding on genotype and malignant state; negative-binomial decoder predicting perturbed counts and ΔX = log1p(pred) − log1p(basal).
(**C**) Evaluation regimes mapped to main figures: unseen-drug generalization on sci-Plex (§1), per-line OOD and few-shot cross-line CV on Tahoe-15 (§2), and patient tumor-context/tissue validation (§3a–c).

## Provenance
`madrix/figures/sec0_architecture.py`. Dataset dimensions from `datasets/exploration/dataset_summary.csv`; tissue QC counts from `maynard_v2_annotation_qc.json`.
