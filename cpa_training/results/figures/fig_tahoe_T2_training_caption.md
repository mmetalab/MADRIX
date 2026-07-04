# Figure T2 — Tahoe held-out-A549 training dynamics (baseline / cluster / continuous)

**Dataset:** Tahoe-100M lung subset (`tahoe_lung_full.h5ad`), A549 held out of training. Three chemCPA models, identical except the genotype-conditioning path, all with MoLFormer drug embeddings, trained 100 epochs on CPU (26 / 36 / 41 min for baseline / cluster / continuous). Curves are per-epoch training-set metrics from each run's `history.csv`.

- **baseline** — no genotype covariate (basal encoder only).
- **cluster** — categorical k-means cluster covariate.
- **continuous** — `MutationEmbedding` (per-line latent = MLP of the 30-d mutation vector).

**Panels.**
- **(a) Reconstruction loss (NB), ↓** — all three converge to essentially the same NB loss (~5.5×10²); genotype conditioning doesn't change overall count reconstruction.
- **(b) R²(mean), ↑** — **baseline highest** (~0.72) > cluster (~0.66) > continuous (~0.65), even on the *training* set.
- **(c) R²(variance), ↑** — the gap is starker: baseline ~0.47, cluster ~0.20, continuous ~0.04.
- **(d) Adversary drug-accuracy, ↓** — all three sit near chance (1/379 ≈ 0.003, dashed), confirming the **basal latent is drug-free** (the disentanglement adversary works on the chemical axis in every model).

**Read.** Two things matter here. (1) Disentanglement of the *drug* axis succeeds (d) — the chemical-conditioning machinery is healthy. (2) **Adding a genotype covariate lowers fit on the training set itself** (b, c): the extra covariate and its adversary consume capacity / complicate optimization without a commensurate gain, and the continuous MLP is the most penalized. This *training-set* signature foreshadows the held-out result (T3) — genotype conditioning isn't merely failing to generalize, it isn't helping in-sample either, consistent with cell-line identity already being captured by the basal encoder (T1c).

**Workflow.** `cpa_training/notebooks/06_mutation_continuous.ipynb` trains each model and logs `history.csv`; this figure reads the three histories (train-mode rows, all metrics densely logged there; valid rows omit the adversary columns). Nature rcParams (Arial, despined, 300-dpi PNG + PDF `fonttype=42`).
