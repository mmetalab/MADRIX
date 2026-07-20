# Modeling story — predicting lung-cancer drug responses with chemCPA (sci-Plex 3 + Tahoe-100M)

> **Status note (2026-07-07).** This is the current narrative summary for the scoped IMPACT analysis. Mentions of LINCS, combo-sciplex, DepMap full-panel genotypes, and Tahoe-27 are deferred-context notes, not active manuscript inputs.

> **Authoritative status entry point:** [`../../madrix/PROJECT_STATUS.md`](../../madrix/PROJECT_STATUS.md) (goals, verified metrics, limitations, next steps). Superseded artifacts: [`../../madrix/LEGACY_INDEX.md`](../../madrix/LEGACY_INDEX.md).

Scope (time-boxed): two single-cell perturbation datasets — **sci-Plex 3** and **Tahoe-100M (lung)** — plus the Maynard 2020 tissue application. LINCS L1000, DepMap full-panel genotypes, and combo-sciplex full-gene are **deferred** (see [dataset_download_status.md](dataset_download_status.md)). This document is the end-to-end modeling narrative: the thesis, the datasets' complementary roles, the model, the evaluation, the results, and the honest limitations. Current planning frame: [`../../madrix/CURRENT_PROJECT_FRAME.md`](../../madrix/CURRENT_PROJECT_FRAME.md).

---

## 1. Thesis

Build a **conditional generative model of single-cell drug response in lung cancer** that generalizes along two axes:
- **chemical** — predict the response to an **unseen drug** from its structure;
- **genotypic** — predict the response of an **unseen cell line** from its mutation profile.

The backbone is **chemCPA** (the SMILES-aware CPA): a cell's expression is encoded to a **disentangled basal latent**, then a **drug embedding** (scaled by dose) and a **cell-context (genotype) embedding** are added, and an NB decoder reconstructs counts. We use **MoLFormer** (768-d transformer embeddings) for the drug axis and a **continuous mutation-vector embedding** for the genotype axis.

The two datasets play complementary roles — one isolates the chemical axis, the other the genotypic axis.

---

## 2. The two datasets

| | **sci-Plex 3 (A549)** | **Tahoe-100M (lung subset)** |
|---|---|---|
| Role | **Development + chemical (OOD-drug) generalization** | **Mutation-aware extension + genotypic (OOD-line) generalization** |
| Cells used | 243,373 (all A549) | 40,707 (15 lines × ≤3,000) |
| Cell lines | 1 (A549 — KRAS+STK11 NSCLC) | 15 lung lines (of 27; depth fixed, line count capped) |
| Drugs | 188 (4-dose ladder) | 379 (parsed sample-metadata doses; current claims are drug-level/cross-line) |
| Genotype | single (constant) | multi-line + bundled driver mutations (30-d panel) |
| Counts | raw UMI (NB) | raw UMI (NB) |
| Why this one | deepest single-cell drug benchmark on disk; many cells/condition → clean chemistry/dose signal | only dataset with **genotype diversity** → the substrate for cross-line generalization |

**Why split the problem this way:** sci-Plex 3 has one genotype but rich chemistry + dose, so it cleanly tests the *drug* axis. Tahoe has many genotypes, so it tests the *cell-line* axis. Neither alone tests both; together they cover the thesis.

---

## 3. Model

chemCPA (`cpa-tools`), NB likelihood, with two custom conditioning paths injected **without forking the core**:

- **Drug axis — MoLFormer.** Each drug's standardized SMILES → MoLFormer `pooler_output` (768-d) → an `nn.Embedding` passed as `cpa.CPA(drug_embeddings=...)`; CPA adds a learned `Linear(768→n_latent)`. Generalizes to unseen drugs because the embedding is a function of structure.
- **Genotype axis — continuous MutationEmbedding.** The `cell_line` covariate's `nn.Embedding` is swapped for a module whose per-line vector is a learned MLP of the line's 30-d driver-mutation vector: `embedding(line) = MLP(M[line])`. A **held-out line still has a genotype row**, so `MLP(M[held-out])` produces a transferable embedding (`madrix/mutation_embedding.py`).

Both are drop-in (same call signatures), so CPA's forward pass, adversarial disentanglement, and data registry are untouched.

---

## 4. Evaluation metrics

**During training** (model selection): NB `recon_loss`; `r2_mean`/`r2_var` (predicted vs true per-condition mean/variance); **disentanglement** by kNN-purity (`disnt_basal` ↓ = basal free of drug, `disnt_after`); adversary drug-accuracy (↓ = basal drug-free). Checkpoint metric: `r2_mean + 0.5·r2_var + e^(disnt_after − disnt_basal)`.

**Post-hoc** (per condition, top-N DEGs, log space): `r2_mean_deg`, `r2_var_deg`, and the strict **`r2_lfc_deg`** (log-fold-change vs control — captures the *effect*, not the baseline). Reported **by split** (train / valid / **ood**) — the OOD box is the generalization headline. Plus dose-response and latent-UMAP diagnostics.

> Use **medians**, not means, for logFC R²: a long tail of weak-effect / low-dose conditions has ill-defined logFC R² and skews the mean.

---

## 5. Results — Part I: sci-Plex 3 A549 (chemical axis)

**Converged training** (epoch 119, ~3.3 h CPU): validation **R²(mean) = 0.87**, R²(var) = 0.39 — benchmark-level reconstruction. Disentanglement stayed weak (`disnt_after`≈`disnt_basal`≈0.006) — a limitation (below).

**OOD-drug generalization** (held-out drugs, top-20 DEG):
- R²(mean) medians remain high across OOD/train/valid splits (**0.9785**, **0.9887**, **0.9855**); **OOD logFC R² median 0.5599 — the *best* of the three splits** (held-out drugs are strong-effect inhibitors the MoLFormer embedding places well). Aggregate logFC *means* are negative (weak-effect tail) — read medians.

**Case study (A549, KRAS-mut NSCLC):**
- **cs1 leaderboard** — 24 lung-relevant drugs ranked; **HDAC inhibitors dominate the top** (Pracinostat 0.9630, Dacinostat 0.9333, Givinostat 0.8617 — mostly OOD).
- **cs2 Givinostat** (OOD HDAC-i) — **logFC R² 0.8617**, accurate + mechanistic (SREBP/lipid program). Primary deep dive.
- **OOD HDAC exemplars** — Pracinostat (0.9630), Dacinostat (0.9333), Givinostat (0.8617) in main Figure 2 panel C.
- **cs4 in-silico screen** — across the 12 held-out drugs, predicted-vs-true effect magnitude **r = 0.9668**: the model **ranks unseen drugs by impact** and generates faithful dose-response + gene profiles.

**Read:** chemCPA + MoLFormer is a credible, benchmark-level model for A549 that **generalizes well to strong-signature unseen drugs** (notably the OOD HDAC class). Legacy `fig_cs3_trametinib_kras` is removed from the story. Current manuscript figure: `madrix/results/figures/main/sec1_sciplex_chemistry.*`; supplementary case-study figures and captions are listed under §1 supplements in `madrix/SUPPLEMENTARY_FIGURES_CELL.md`.

---

## 6. Results — Part II: Tahoe lung (genotypic axis, held-out cell line)

The harder test: hold out an **entire cell line** (A549) and predict its drug responses from genotype.

**Phase 2 — first attempt (thin subset, k-means cluster covariate): negative.**
On the original 15-line / ~500-cell-per-line subset (~2–3 cells/drug), held-out A549 prediction failed and the cluster covariate *hurt*: held-out-A549 logFC R² median −8.8 (baseline) vs −18.3 (k-means cluster). Causes: (a) held-out-*line* is far harder than held-out-*drug* (the encoder never saw A549), (b) the subset was too thin, (c) a coarse 5-cluster embedding imposes cluster-average profiles on the held-out line.

**Re-materialization (TODO #1, partial).** Reprocessed 122 Tahoe shards → **40,707 cells across 15 lines** (13 lines at the 3,000-cell cap; NCI-H2122 = 1,028 and NCI-H596 = 679), 516 DMSO controls, and ~392 counts/cell — ~6–14× deeper than before (the thinness that caused the failure is fixed). The 12 remaining lung lines were not in the sampled shards (line diversity still capped at 15/27).

**Phase 2b — continuous mutation vector on the deeper data (the proper test): robust negative.**
Three A549-held-out models with MoLFormer drugs: **baseline** (no genotype), **cluster** (k-means categorical), **continuous** (`MutationEmbedding` = MLP of the 30-d mutation vector). Question: does the continuous genotype representation beat baseline on the unseen line? Evaluated on **94 held-out-A549 conditions** (top-20 DEG; CPU train times 26/36/41 min):

| Model | R²(mean) median | R²(logFC) median | beats baseline (per-drug) |
|---|---|---|---|
| **baseline** (no genotype) | **0.878** | **−0.485** | — |
| cluster (k-means) | 0.845 | −0.786 | — |
| continuous (`MutationEmbedding`) | 0.788 | **−1.460** | **14 %** of drugs |

Two findings: (1) **deeper data fixed the thin-data reconstruction failure** — R²(mean) of the unseen line rose to **0.88** (vs ~0.30 on the thin subset); (2) **but explicit genotype conditioning does not help held-out-line generalization — it hurts**, and the more expressive continuous mapping hurts most (R²(logFC) median −0.49 → −1.46; continuous beats baseline on only 14% of drugs). Interpretation: with only **14 training lines**, the genotype→effect MLP overfits the seen lines and extrapolates badly to A549, while the **basal encoder already carries the line's identity** — so the added genotype embedding is redundant and injects extrapolation bias. **The bottleneck is line diversity, not the conditioning machinery.** Held-out-line *effect* (logFC) prediction remains weak at this line count; the canonical evaluation is the all-target few-shot CV (`sec2_tahoe_genotype`, `tahoe15_fewshot_cv.csv`).

**Per-line and few-shot update — the tractable mutation-aware regime.**
Per-line held-out-drug models work when the target line is observed: **10/14** evaluable lines have positive median logFC R² (A549 strongest at **0.674**). In the canonical all-target **few-shot** CV, where target lines contribute control cells but their drug-treated cells are held out, `MutationEmbedding` beats a free line embedding in **58.2% of 1,460 paired target-drug comparisons** (2,920 model-condition rows; median Δ R²_logFC = 0.1498). **A549** and **SHP-77** benefit strongly, while NCI-H23 and SW 1271 lose, so the benefit is real but line-specific. Single-source cross-line transfer remains poor (off-diagonal logFC median -5.4224) and is documented in supplementary `sec2_supp_transfer_matrix` only — not the main Figure 3 claim. Full record: `madrix/TAHOE_RESULTS_PACK.md`, main figure `sec2_tahoe_genotype`, and supplementary `sec2_supp_transfer_matrix`, `sec2_supp_fewshot_mutation`.

---

## 7. Limitations (honest)

- **Line diversity ceiling — the headline limitation:** 15 of 27 lung lines (shard sampling). Phase 2b showed genotype conditioning *hurts* zero-shot held-out-line prediction at 14 training lines, while few-shot cross-line transfer helps only relatively. More genotypes is the prerequisite for testing whether the continuous-mutation mapping can improve absolute effect magnitude; needs targeted shard retrieval + ideally DepMap full-panel genotypes.
- **Weak disentanglement:** even converged, `disnt_after`≈`disnt_basal` — the perturbed latent is only weakly drug-resolved; stronger adversarial weighting (`reg_adv`, adv-warmup) is the lever.
- **Deferred data:** LINCS L1000 (#2), DepMap full-panel genotypes (#3), combo-sciplex full-gene (#4) — out of scope for this time-box.
- **CPU compute:** sci-Plex converged in 3.3 h; larger/multi-line runs would benefit from GPU.

---

## 8. Artifacts & reproducibility

| Stage | Notebook / file |
|---|---|
| sci-Plex prep | `madrix/notebooks/01_sciplex3_prep.ipynb` → `datasets/sciplex3_a549_cpa.h5ad` |
| sci-Plex train (converged) | `madrix/run_phase_c.py` → `lightning_logs/sciplex3_a549_molformer/` |
| sci-Plex eval | `madrix/notebooks/03_evaluate.ipynb` → `results/metrics.csv`, `results/figures/main/sec1_sciplex_chemistry.*`, supplementary `sec1_supp_eval_accuracy.*` |
| sci-Plex case study | `madrix/notebooks/04_case_study.ipynb` → S5 supplementary/legacy `fig_cs1–cs4` artifacts |
| Tahoe re-materialize | `madrix/run_rematerialize.py` → `datasets/tahoe_lung_full.h5ad` |
| Continuous genotype module | `madrix/mutation_embedding.py` |
| Mutation-aware CV | `madrix/run_tahoe15_fewshot_cv.py`, `TAHOE_15LINE_CV_REPORT.md` |
| Config | `madrix/configs/sciplex3_chemcpa.py` |

Env: `cpa` conda (Python 3.9, torch 2.0, scvi-tools, transformers 4.45, scanpy 1.10). All figures Nature-styled with companion `*_caption.md`.

---

## 9. Bottom line

On the **chemical axis**, the model works: benchmark reconstruction and demonstrable OOD-drug generalization on A549, with OOD HDAC class case studies (Pracinostat, Dacinostat, Givinostat) and a strong in-silico effect screen. On the **genotypic axis**, per-line held-out-drug models work when the target line is observed; few-shot `MutationEmbedding` beats a free line embedding in 58.2% of paired all-target comparisons (A549 and SHP-77 case studies), though absolute logFC magnitude remains weak. Zero-shot held-out-line transfer is out of scope (supplementary only). The most impactful next levers are **richer genotype features** and **program-level tissue validation**; Tahoe-27 retrieval remains a useful background audit, not a blocker for the current IMPACT manuscript.
