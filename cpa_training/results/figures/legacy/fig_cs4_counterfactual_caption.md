# Figure CS4 — counterfactual / in-silico screen of held-out (OOD) drugs

**Files:** `fig_cs4_counterfactual.pdf` / `.png`
**Case study:** the generative-application figure (after CS1–CS3; see [../CASE_STUDY_PLAN.md](../CASE_STUDY_PLAN.md)).
**Dataset:** sci-Plex 3 A549 (KRAS-mut NSCLC) · **Model:** converged chemCPA (NB) + MoLFormer 768-d embeddings.

## Caption
**chemCPA as an in-silico screen: predicting A549 responses to held-out drugs from structure alone.**
For the **12 held-out (OOD) drugs** — never seen in training, represented only by their MoLFormer structural embedding — the model generates A549 transcriptomic responses.
(**a**) Effect-magnitude screen: true vs. predicted mean |log-fold-change| (top-20 DEG) at 10 µM, one point per OOD drug.
(**b**) Per-held-out-drug accuracy: top-20 logFC R² for each OOD drug (green = positive).
(**c**) Generated dose-response for the best-predicted OOD drug across 10/100/1,000/10,000 nM, true vs. predicted.
(**d**) Generated gene-level top-20-DEG profile for that drug, true vs. predicted.

## Detailed workflow
1. Identify OOD drugs (`adata.obs['split']=='ood'`); load the converged model, `model.predict` → `obsm['CPA_pred']`.
2. For each OOD drug at 10 µM: top-20 DEGs from `uns['rank_genes_groups_cov']`; compute true and predicted mean log-fold-change vs. DMSO; record effect magnitude `mean(|logFC|)` and `r2_score(true_lfc, pred_lfc)`.
3. (a) scatter of true vs predicted magnitude with Pearson r; (b) per-drug R² bars; (c)/(d) dose-response and gene profile for the top OOD drug by R².
4. matplotlib, Arial, despined, panel letters; 300-dpi PNG + editable PDF.

## How to read it
Panel (a) tests whether the model can **rank unseen drugs by their transcriptional impact** (points on the diagonal). Panel (b) shows which held-out drugs are predicted well. (c)/(d) demonstrate the generative output — a full predicted dose-response and gene program for a drug absent from training.

## Results (converged Phase-C model)
- **The model ranks held-out drugs by effect (panel a): Pearson r = 0.97** between true and predicted effect magnitude across the 12 OOD drugs — strong, potent drugs (Givinostat, Quisinostat, Dacinostat) are correctly predicted as high-impact; Trametinib as low.
- **Per-drug accuracy (panel b):** all HDAC inhibitors among the held-out set are positive (Pracinostat, Dacinostat, Givinostat, Quisinostat, Belinostat, Tucidinostat), as are Patupilone, Roscovitine and Nintedanib; the HSP90 inhibitors (Tanespimycin, Alvespimycin) and **Trametinib** are the negatives.
- **Generated dose-response (panel c)** for the best OOD drug, **Pracinostat (HDAC-i)**: the predicted curve tracks the true dose-escalation.
- **Generated gene profile (panel d):** predicted top-DEG log-fold-changes (COL26A1, MALAT1, …) match the true profile.

**Takeaway:** for unseen drugs, chemCPA produces calibrated, structure-driven response predictions — accurate effect *ranking* (r=0.97) and faithful dose-response/gene profiles for strong-signature drugs — the core capability for *in-silico* screening of NSCLC therapeutics. The HSP90/MEK negatives mark where structure-only conditioning is insufficient and pathway/genotype context is needed.

## Status
**Converged Phase-C model** (epoch 119). Final figure.

## Provenance
`cpa_training/notebooks/04_case_study.ipynb` (CS4 cell). Data: `cpa_training/results/metrics.csv` + model predictions.
