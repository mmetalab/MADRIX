# Figure CS3 — Trametinib (MEK inhibitor, OOD): the clinically pivotal KRAS case

**Files:** `fig_cs3_trametinib_kras.pdf` / `.png`
**Case study:** drug 2 of 2 deep dives (see [../CASE_STUDY_PLAN.md](../CASE_STUDY_PLAN.md)); accompanies Figure CS2 (Givinostat).
**Drug:** Trametinib (GSK1120212), **MEK1/2 inhibitor** · **held-out (OOD)** · **Dataset:** sci-Plex 3 A549 (KRAS-mut NSCLC) · **Model:** chemCPA (NB) + MoLFormer 768-d embeddings.

## Caption
**The held-out MEK inhibitor Trametinib — the KRAS→MEK axis of A549 — is the hardest case for chemCPA.**
A549 (KRAS G12S NSCLC) cells, Trametinib at 10 µM. Trametinib blocks MEK1/2 directly downstream of the line's KRAS driver, making it the most clinically relevant perturbation here; it is **held-out (OOD)**.
(**a**) Predicted vs. true mean expression, top-20 DEGs (identity dashed).
(**b**) Predicted vs. true log-fold-change vs. DMSO, top-20 DEGs.
(**c**) Dose-response: mean |log-fold-change| over top-20 DEGs across 10/100/1,000/10,000 nM, true vs. predicted.
(**d**) Gene-level top-20 DEG log-fold-changes, true vs. predicted, by gene symbol.

## Detailed workflow
Identical pipeline to Figure CS2 (`deep_dive()` in `04_case_study.ipynb`), applied to `A549_Trametinib (GSK1120212)`: `model.predict` → top-20 DEGs from `uns['rank_genes_groups_cov']` → per-panel R² and dose curves vs. the DMSO control, gene-level bars labelled by symbol.

## How to read it
Same as CS2: diagonal/overlap = success. Here the informative outcome is a **failure mode** — see whether predictions under-shoot (compressed toward zero) and whether the dose-response is flat, indicating the model has not captured the MEK-inhibition program from structure alone.

## Results (converged Phase-C model)
**How:** converged model (epoch 119), `model.predict` on the full A549 dataset.
**What we observe:**
- **Mean expression** R² = **0.96**, but predictions still **under-shoot** the perturbation (points below identity in a).
- **Log-fold-change** R² = **−0.28** — **much improved over the template (−1.97 → −0.28)**: the scatter now shows a clear positive trend, but predicted logFC remains **compressed** (predicts up to ~0.25 where true reaches ~0.5).
- **Dose-response partially recovered** — the predicted curve now rises with dose (≈0.11 → 0.12) but stays well below the true curve (≈0.15 → 0.18): the model captures the *direction* but under-scales the MEK-inhibition magnitude.
- **Gene-level under-prediction persists** — true top DEGs (`NEAT1`, `MALAT1`, **`GPRC5A`** — a MAPK-responsive lung tumour-suppressor — `PTPRJ`, `GLIS3`, `CA12`) have larger true than predicted log-fold-changes, though the gap narrowed vs the template.

**Takeaway (honest):** the converged model substantially improves the held-out MEK-inhibitor prediction (−1.97 → −0.28) and now gets the direction right, but the subtle KRAS→MEK signature remains **under-scaled** — the hardest case in the study. This contrast with Givinostat (OOD logFC R² 0.86) shows the model extrapolates well to strong, broad signatures and struggles with subtle, pathway-specific ones — directly motivating **mutation-/pathway-aware conditioning** (the project's next phase).

## Status
**Converged Phase-C model** (epoch 119). Final figure.

## Provenance
`cpa_training/notebooks/04_case_study.ipynb` (`deep_dive('Trametinib (GSK1120212)', ...)`). Config: `cpa_training/configs/sciplex3_chemcpa.py`.
