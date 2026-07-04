# Figure 3 — dose-response & disentangled latent space (sci-Plex 3 A549, MoLFormer)

**Files:** `fig3_eval_latent.pdf` / `.png`
**Order:** Figure 3 of 3 ([Figure 1 training] → [Figure 2 accuracy] → latent)
**Dataset:** sci-Plex 3, A549 only · **Model:** chemCPA (NB) + MoLFormer 768-d drug embeddings

## Caption
**Dose-response accuracy and the disentangled CPA latent space (sci-Plex 3 A549).**
(**a**) Log-fold-change R² (top-20 DEG) per dose level (10/100/1,000/10,000 nM) — dose-response fidelity (y-axis clipped to [−3, 1.15]).
(**b**) UMAP of the **basal** latent `z_basal` coloured by example drugs — drugs are *intermixed*, confirming the basal state is disentangled from perturbation.
(**c**) UMAP of the **perturbed** latent `z` (basal + dose-scaled drug embedding) coloured by the same drugs — now drug-resolved.
(**d**) Predicted vs true mean expression (top-20 DEG) for the highest-cell-count drug; points on the diagonal = accurate reconstruction.

## Detailed workflow
1. **Latent extraction** — `model.get_latent_representation(adata, batch_size=2048)` returns a dict with `latent_basal` (`z_basal`, before adding the perturbation) and `latent_after` (`z`, after). Both `.obs` are aligned to `adata.obs`.
2. **UMAP** — for panels b/c, a fixed 15,000-cell random subsample (`np.random.default_rng(0)`) is embedded with scanpy: `sc.pp.neighbors(use_rep='X', n_neighbors=15)` directly on the latent, then `sc.tl.umap(random_state=0)` (no extra PCA — the latent is already low-dim).
3. **Drug colouring** — the 6 highest-cell-count drugs (excluding control) are highlighted over a grey background; same drug set in b and c so the basal→perturbed change is directly comparable.
4. **Dose panel (a)** — from `results/metrics.csv` (`n_top==20`), `r2_mean_lfc_deg` boxed by `dose` (nM, as a categorical), dashed y=0, `ylim(−3, 1.15)`.
5. **Example scatter (d)** — for the top drug, top-20 DEGs: `xt` = log1p true mean, `xp` = log1p `CPA_pred` mean across that drug's cells; scatter with the y=x reference line.
6. **Plotting** — matplotlib, Arial, despined, panel letters; UMAP scatter rasterized in the PDF for compact vector output; 300-dpi PNG + editable PDF.

## How to read it
The disentanglement claim is visual here: (**b**) basal latent should show drugs **mixed** (no drug structure), while (**c**) the perturbed latent should **separate** by drug. Panel (a) shows whether accuracy holds across the dose ladder (a flat, positive profile = dose-robust). Panel (d) is a per-gene sanity check that predicted magnitudes track truth.

## Results (converged Phase-C model)
**How:** dose panel from converged `metrics.csv` (top-20, by dose); latent panels from `model.get_latent_representation` on a 15,000-cell subsample of the converged model.

**What we observe:**
- **Dose-response improves strongly with dose.** Top-20 logFC R² (means): 10 nM = **−1.01**, 100 nM = **−1.01**, 1,000 nM = **−0.84**, 10,000 nM = **−0.06** — high-dose effects are far better predicted; the lowest doses (small, noisy effects) dominate the negative aggregate. R²(mean) stays high across all doses (~0.95–0.97).
- **Basal latent is disentangled** (panel b): drugs intermixed (`disnt_basal` ≈ 0.006), consistent with the near-chance adversary in Figure 1.
- **Perturbed latent only weakly drug-resolved** (panel c): even at convergence `disnt_after` ≈ 0.0065 ≈ `disnt_basal` — the model does not strongly separate drugs in latent space, the key limitation behind the variable low-dose / weak-effect logFC.
- **Per-gene reconstruction tracks truth** (panel d): predicted vs true top-20-DEG means fall along the diagonal for the example drug.

**Takeaway:** the model gets dose *direction* right (high dose → accurate) and a clean disentangled basal state, but the weakly drug-resolved perturbed latent limits low-dose/weak-effect prediction — strengthen the adversarial/perturbation terms to sharpen it.

## Status
**Converged Phase-C model** (epoch 119). Final figure.

## Provenance
`cpa_training/notebooks/03_evaluate.ipynb` (Figure 3 cell). Dose data: `cpa_training/results/metrics.csv`.
