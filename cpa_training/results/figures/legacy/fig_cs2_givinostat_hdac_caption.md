# Figure CS2 — Givinostat (HDAC inhibitor, OOD): a well-predicted lung-cancer case

**Files:** `fig_cs2_givinostat_hdac.pdf` / `.png`
**Case study:** drug 1 of 2 deep dives (see [../CASE_STUDY_PLAN.md](../CASE_STUDY_PLAN.md)); accompanies Figure CS3 (Trametinib).
**Drug:** Givinostat (ITF2357), pan-**HDAC inhibitor** · **held-out (OOD)** · **Dataset:** sci-Plex 3 A549 (KRAS-mut NSCLC) · **Model:** chemCPA (NB) + MoLFormer 768-d embeddings.

## Caption
**chemCPA accurately predicts the A549 transcriptomic response to the held-out HDAC inhibitor Givinostat.**
A549 (KRAS-mutant NSCLC) cells, Givinostat at 10 µM (top dose). Givinostat was **never seen during training** (OOD split); its drug representation comes only from the MoLFormer embedding of its structure.
(**a**) Predicted vs. true mean expression across the top-20 differentially expressed genes (DEGs); dashed line = identity.
(**b**) Predicted vs. true log-fold-change (vs. DMSO control) for the same DEGs — tests whether the *direction and magnitude* of the perturbation are captured.
(**c**) Dose-response: mean |log-fold-change| over the top-20 DEGs across 10/100/1,000/10,000 nM, true vs. predicted.
(**d**) Gene-level top-20 DEG log-fold-changes, true vs. predicted, by gene symbol — for mechanistic inspection.

## Detailed workflow
1. **Predict** — `model.predict()` writes reconstructed counts to `adata.obsm['CPA_pred']`; control reference `xc` = log1p DMSO counts.
2. **Select** — DEGs = `adata.uns['rank_genes_groups_cov']['A549_Givinostat (ITF2357)'][:20]`; cells = Givinostat @ 10,000 nM.
3. **Panels** — (a) `r2_score(true_mean, pred_mean)`; (b) log-fold-change `true_mean − xc_mean` vs `pred_mean − xc_mean`, `r2_score`; (c) for each dose, mean of |logFC| over DEGs (true & predicted); (d) horizontal bars of true vs predicted logFC, genes ordered by true logFC, labelled with `adata.var_names` symbols.
4. **Style** — matplotlib, Arial, despined, panel letters; 300-dpi PNG + editable PDF.

## How to read it
Points on the diagonal in (a)/(b) and overlapping true/predicted curves in (c) mean the model reproduces the response; matching bar heights in (d) mean the *right genes* move the *right way*. Because Givinostat is OOD, this is a direct test of chemical extrapolation.

## Results (converged Phase-C model)
**How:** converged model (epoch 119), `model.predict` on the full A549 dataset.
**What we observe:**
- **Mean expression** R² = **0.92** — DEG means on the identity line.
- **Log-fold-change** R² = **0.86** — predicted logFC tracks true; the model captures the *effect* of a drug it **never saw** (OOD). Improved over the template model (0.74 → 0.86).
- **Dose-response captured** — predicted mean |logFC| overlays the true curve across all four doses (flat at low dose, sharp rise at 10 µM).
- **Mechanism correct** — leading DEGs form a coordinated **lipid / sterol-metabolism (SREBP) program** — `SCD`, `INSIG1`, `SREBF1`, `FADS1`, `ACSBG1`, `COL26A1` — a known HDAC-inhibitor signature; predicted bars match true gene-for-gene.

**Takeaway:** for an unseen epigenetic drug, chemCPA predicts the A549 response **accurately and mechanistically** (OOD logFC R² 0.86) — the proof-of-concept for *in-silico* screening of NSCLC epigenetic therapies, and the strongest evidence in the study that the MoLFormer embedding generalizes.

## Status
**Converged Phase-C model** (epoch 119). Final figure.

## Provenance
`cpa_training/notebooks/04_case_study.ipynb` (`deep_dive('Givinostat (ITF2357)', ...)`). Config: `cpa_training/configs/sciplex3_chemcpa.py`.
