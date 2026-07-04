# Figure P2b — Continuous mutation-vector conditioning, held-out A549 (Tahoe lung, deeper data)

**Dataset:** Tahoe-100M lung subset (`datasets/tahoe_lung_full.h5ad`) — 15 lung lines × ≤3,000 cells (40,707 cells, 516 DMSO controls, ~392 counts/cell), 5,000 HVG, 30-d driver-mutation vector per line. **This is the genotypic-axis test, not sci-Plex.** Supersedes `fig_phase2_mutaware_a549` (thin 500-cell subset).

**Experiment.** A549 (KRAS+STK11 NSCLC) is **entirely held out** of training (cell-blind / Unseen-cell-line split); the model must predict its drug responses from the other 14 lines. Three models, identical except the genotype-conditioning path, all with MoLFormer drug embeddings:
- **baseline** — no genotype covariate (cell-line embedding off; the basal encoder is the only source of line identity).
- **cluster** — categorical k-means cluster covariate (A549 assigned to cluster 0 from its training-line neighbours).
- **continuous** — `MutationEmbedding`: per-line latent = MLP(30-d mutation vector), so the held-out line still gets a genotype-derived embedding via `MLP(M[A549])`.

Evaluated on **94 held-out-A549 conditions** (top-20 DEG, log space). Training times: baseline 26 min, cluster 36 min, continuous 41 min (CPU).

**Panels.**
- **(a) R²(mean), top-20 DEG** — median **baseline 0.878**, cluster 0.845, continuous 0.788. Deeper data lifts mean-expression reconstruction of the unseen line to benchmark level (vs ~0.30 on the thin subset) — but the no-genotype baseline is **highest**.
- **(b) R²(logFC), top-20 DEG** — median **baseline −0.485**, cluster −0.786, continuous **−1.460**. Effect (log-fold-change) prediction for a held-out line stays negative regardless of conditioning, and genotype conditioning makes it **worse**; the continuous MLP is the worst.
- **(c) Per-drug scatter** (continuous vs baseline logFC R², dashed = parity) — continuous beats baseline on only **14%** of A549 drugs; the cloud sits below the parity line.

**Result (robust negative).** With deeper data the *reconstruction* of an unseen line is now strong (a), but **explicit genotype conditioning does not help held-out-line generalization — it hurts**, and the more expressive continuous mapping hurts most (b, c). Interpretation: with only 14 training lines, the genotype→effect MLP overfits the seen lines and extrapolates poorly to A549, while the basal encoder *already* carries the line's identity — so the added genotype embedding is redundant and injects extrapolation bias. The bottleneck is **line diversity**, not the conditioning machinery: a genotype→effect map needs many more training genotypes than 15 to generalize (motivates full 27-line Tahoe + DepMap full-panel genotypes). The honest read: deeper data fixed the thin-data reconstruction failure but the cell-blind *effect* prediction remains unsolved at this line count.

**Workflow.** `cpa_training/notebooks/06_mutation_continuous.ipynb` — load `tahoe_lung_full.h5ad` → sanitize drug names (`+`→`plus`) + MoLFormer embeddings → k-means clusters + ordered mutation matrix (`mutation_embedding.ordered_mutation_matrix`) → for each of {baseline, cluster, continuous} train chemCPA (A549 held out as `ood`, predict in-memory — the continuous module is swapped post-construction and does not round-trip through `cpa.CPA.load`) → per-condition top-20-DEG R²(mean)/R²(logFC) on held-out A549 → panels a–c. Nature rcParams (Arial, despined, 300-dpi PNG + PDF `fonttype=42`).
