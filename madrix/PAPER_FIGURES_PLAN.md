# Combined main-figure plan — TranSiGen + PRnet style, on our chemCPA / sci-Plex + Tahoe

> **Status note (2026-07-07).** Ideation/reference plan, not the authoritative figure map. The current manuscript figure set is `results/figures/main/`, with captions and claims tracked by `MANUSCRIPT_ASSETS_MANIFEST.json`, `RESULTS_SECTIONS_CELL.md`, and `SUPPLEMENTARY_FIGURES_CELL.md`.

Two reference papers (both Nat Commun 2024), both solving our exact problem (predict chemical-induced transcriptional responses from basal expression + compound representation, generalizing to unseen drugs / cell lines):
- **TranSiGen** (`references/Deep representation learning ...pdf`) — VAE; PCC reconstruction; chemical-/cell-blind splits; **KPGT vs ECFP4** representation comparison; ΔX UMAP by cell line; pancreatic in-silico screen.
- **PRnet** (`references/Predicting transcriptional responses ...pdf`) — perturbation-conditioned generative model; benchmark vs **Linear/MLP/CPA** across **Random / Unseen-compound / Unseen-cell-line / Unseen-pathway** splits; **Pearson of log(FC)** + **R²** metrics; latent t-SNE; gene-program heatmap/violins/GSEA; **SCLC + CRC** in-silico screen.

Our model (chemCPA + MoLFormer drug embeddings + continuous `MutationEmbedding` genotype) and data (sci-Plex 3 A549 = chemical axis; Tahoe lung = genotypic axis) map cleanly onto both. **MoLFormer ↔ KPGT** (pretrained molecular rep) vs **RDKit-Morgan ↔ ECFP4** (fingerprint).

## Shared conventions to adopt (from both papers)
- **Metrics:** **Pearson of log(FC)** (both) and **R²** (PRnet) per condition, plus **PCC of the full reconstructed profile** (TranSiGen). Report "in compounds" (mean logFC per compound) and "in cov_compounds" (per cell-line×compound) like PRnet.
- **Split naming:** **Random · Unseen-compound (chemical-blind) · Unseen-cell-line (cell-blind)** — unify both papers' terminology.
- **Baselines/ablation:** **MoLFormer vs RDKit-Morgan** (KPGT-vs-ECFP4 analog) and a **no-genotype baseline** (PRnet compares Linear/MLP/CPA — we compare conditioning variants).

## The combined figure set (4 figures)

### Figure 1 — Overview & architecture  *(TranSiGen F1 + PRnet F1)*
- **(a) Problem formulation** — basal profile + (drug structure, dose) → predicted response; red arrows for the transcriptional change (PRnet F1a style).
- **(b) chemCPA architecture** — basal encoder → `z_basal`; **+ MoLFormer(SMILES)·dose** + **MutationEmbedding(genotype)** → `z`; → NB decoder → X̂2 / X2′ / ΔX′ (TranSiGen F1b style, our modules).
- **(c) Applications / screening workflow** — OOD-drug · held-out-line · in-silico lung screen (both F1c).
- Build: matplotlib schematic. **Now** (no model needed).

### Figure 2 — Benchmark across splits & representations  *(PRnet F2 + TranSiGen F2a/b/F3)*
- **(a)** **Pearson of log(FC)** + **R²** across the three splits (**Random / Unseen-compound (sci-Plex) / Unseen-cell-line (Tahoe)**), "in compounds" and "in cov_compounds" — the unified benchmark (PRnet F2a/b).
- **(b)** **Representation ablation: MoLFormer vs RDKit-Morgan** on the Unseen-compound split (KPGT-vs-ECFP4 analog), + no-genotype vs continuous-genotype on the Unseen-cell-line split.
- **(c)** **Performance vs effect size** — PCC vs corr(X1,X2) bins (TranSiGen F2b).
- **(d)** **Latent representation** — ΔX (true) vs ΔX′ (predicted) UMAP/t-SNE colored by **cell line** (Tahoe) / MoA (sci-Plex) (TranSiGen F2c + PRnet F2c).
- Build: needs PCC metric + the Morgan ablation run; (a/b/c sci-Plex now); cell-line panels after **Phase 2b**.

### Figure 3 — Gene-program interpretation  *(PRnet F3)*
- **(a)** Predicted-vs-true **log(FC) heatmap**: genes × cell lines for one drug. Use **Vorinostat** (a pan-HDAC — the very drug PRnet F3 uses, and it's in sci-Plex 2) or **Givinostat** (our OOD HDAC-i star). Tahoe gives the multi-cell-line axis.
- **(b)** **Top-5 up/down DEG violins** across cell lines, predicted vs true (PRnet F3b).
- **(c)** **Pathway enrichment** (GSEA/KEGG or over-representation) of predicted vs true DEGs for that drug (PRnet F3c).
- Build: predictions across cell lines (Tahoe) — after **Phase 2b**; needs a small GSEA/enrichment step (`gseapy` or hypergeometric on a gene-set).

### Figure 4 — In-silico lung-cancer screen  *(PRnet F4 + TranSiGen F6, our cs1/cs4)*
- **(a)** Lung-drug **leaderboard** by predicted accuracy (our `fig_cs1`).
- **(b)** **OOD effect-magnitude screen** — true vs predicted impact across held-out drugs (our `fig_cs4`, r=0.9668).
- **(c)** Generated dose-response + gene profile for a top candidate (our cs4 c/d).
- Honest scope: **in-silico only** — no wet-lab validation (both papers' wet-lab panels are out of scope).
- Build: **mostly done** (reuse cs1/cs4); reframe with PRnet's screening-workflow framing.

## What we adopt vs. cannot match
- **Adopt:** architecture overview, split-based benchmark (PCC/R²/logFC), representation ablation (MoLFormer vs Morgan), latent viz, gene-program heatmap/violin/GSEA, in-silico screen.
- **Cannot match:** wet-lab validation (TranSiGen pancreatic, PRnet SCLC/CRC); target-based virtual screening (TranSiGen F4); drug-sensitivity labels (TranSiGen F5) — no labelled data.

## New work required (beyond existing results)
1. **PCC + logFC Pearson metrics** added to the eval (alongside R²) — small.
2. **MoLFormer-vs-Morgan ablation** on the sci-Plex Unseen-compound split — one extra run (the highest-value new experiment; KPGT-vs-ECFP4 analog).
3. **ΔX latent UMAP/t-SNE** (true vs predicted) — Tahoe multi-line.
4. **GSEA/pathway enrichment** for Fig 3c — add `gseapy` or a hypergeometric test.
5. **Architecture schematic** (Fig 1) — matplotlib.

## Dependencies & build order
1. **Fig 1** (schematic) and **Fig 4** (reuse cs1/cs4) — **now**.
2. **Fig 2a–c** (sci-Plex) + the **Morgan ablation** — **now** (independent of Phase 2b).
3. **Fig 2d, Fig 3** (Tahoe multi-cell-line) and the **cell-line benchmark panel** — after **Phase 2b** completes.
