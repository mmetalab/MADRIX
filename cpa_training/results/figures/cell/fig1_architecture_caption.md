# Figure 1 — mutation-aware chemCPA overview

**Files:** `fig1_architecture.pdf` / `.png` / `.tiff`
**Order:** Figure 1 of 5 (Cell manuscript map)
**Model:** chemCPA (NB decoder) + MoLFormer drug embeddings + MutationEmbedding

## Caption
**Mutation-aware compositional perturbation autoencoder for lung cancer drug response.**
(**A**) Three training data axes: sci-Plex 3 A549 chemical perturbation (243k cells, 4,586 genes), Tahoe lung cell-line compendium (15 lines, ~41k cells), and Maynard 2020 patient tumor scRNA-seq (19,777 cells, 633 treatment-naïve malignant controls across 7 patients).
(**B**) Model architecture: basal count encoder → latent *z*; MoLFormer SMILES+dose conditioning; mutation/context embedding on genotype and malignant state; negative-binomial decoder predicting perturbed counts and ΔX = log1p(pred) − log1p(basal).
(**C**) Evaluation regimes mapped to main figures: unseen-drug generalization on sci-Plex (Fig 2), per-line OOD and few-shot cross-line CV on Tahoe-15 (Fig 3), and patient leave-one-patient-out tissue validation (Fig 4–5).

## Provenance
`cpa_training/plot_fig1_architecture.py`. QC counts from `maynard_v2_annotation_qc.json`, `sciplex3_tahoe5000_qc.json`.
