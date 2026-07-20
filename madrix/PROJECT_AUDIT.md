# Project audit — datasets, figures, results: issues & solutions

Snapshot review of everything built so far (sci-Plex 3 + Tahoe scope). Severity: 🔴 blocks the science · 🟠 should fix · 🟡 hygiene.

## A. Datasets

| Issue | Sev | Detail | Solution |
|---|---|---|---|
| **Tahoe line diversity 15/27** | 🟠 | Re-materialization reached 15 lung lines, with 14 evaluable targets for the current all-target CV. This is sufficient for the scoped IMPACT manuscript but still limits genotype→effect learning. | Keep Tahoe-15 as the current manuscript substrate; defer targeted 27-line shard retrieval to post-manuscript expansion. |
| **Canonical Tahoe subset** | 🟠 | `tahoe_lung_full.h5ad` (33 MB, 40,707 cells across 15 lung lines; 13 lines at the 3,000-cell cap) is now the canonical modeling file. Older thin-subset notebooks/docs may still mention `tahoe_lung_subset_sub.h5ad`. | Treat `tahoe_lung_full.h5ad` as canonical; avoid using stale Phase-0/1/2 tutorial notebooks for current conclusions. |
| **Tahoe dose metadata patched** | ✅ resolved | `tahoe_lung_full.h5ad` now carries `dose_value`/`log_dose` parsed from Tahoe `sample_metadata` (QC: `results/tahoe_dose_patch_qc.json`; six observed dose values including DMSO). | Keep cross-line claims framed as drug-level effects until a dedicated Tahoe dose-response analysis is run; legacy scripts that overwrite dose are historical. |
| **`snapshot_download` hangs** | 🟠 | Hung 38 min after downloading 122 shards (HF Hub connectivity). | Use `HF_HUB_OFFLINE=1` + reprocess cache (done), or per-file `hf_hub_download` for new shards. Documented in `run_rematerialize.py`. |
| **Shard cache 11 GB** | 🟡 | `datasets/tahoe_shards/` (122 shards) — large; gitignored. | Keep while iterating on Tahoe; delete when done (`rm -rf datasets/tahoe_shards`). |
| **sci-Plex 3: 1 drug dropped** | 🟡 | 187/188 drugs (one unresolved SMILES). | Negligible; could hand-map the one name if needed. |
| **Unused datasets in folder** | 🟡 | `Norman2019_*`, `kang_*`, `combosciplex_preprocessed` — not part of this scope. | Ignore (gitignored); note they're unrelated. |

## B. Figures

| Issue | Sev | Detail | Solution |
|---|---|---|---|
| **Phase-2 figure superseded** | ✅ resolved | Phase-2/2b held-out-line figures and pilot CSVs were removed 2026-07-08. | Use Tahoe-15 all-target few-shot CV (`sec2_tahoe_genotype`) as the headline mutation-aware result. |
| **Retired expr_features exploration** | ✅ resolved | The old `datasets/expr_features/` outputs (`figL1_tahoe_lung`, figG/L2/L3/L4, and gene-overlap tables) used stale thin-subset inputs and have been removed from the active tree. | Use `datasets/exploration/` for current E1/E2/E3 exploration figures. Regenerate any broad gene-overlap analysis from `tahoe_lung_full.h5ad` only if it becomes manuscript-relevant again. |
| **Figure provenance** | 🟡 | Current folders are intentionally separated: `datasets/exploration/` for scoped data exploration, `datasets/drug_features/` for drug/MoA exploration, `madrix/results/figures/` for modeling results. | `RESULTS_INDEX.md` is the authoritative model-figure index. |

## C. Results & model

| Issue | Sev | Detail | Solution |
|---|---|---|---|
| **Weak disentanglement** | 🔴 | Converged sci-Plex: `disnt_after`≈`disnt_basal`≈0.006 — the perturbed latent is barely drug-resolved; the AE optimizes reconstruction while the adversary is too weak. Likely contributes to negative weak-effect logFC. | Hyperparameter sweep: raise `reg_adv` (10→25–50), `pen_adv`, `n_epochs_adv_warmup`; consider `adv_steps>1`. Cheap to test on a subsample. |
| **Negative aggregate logFC means** | 🟠 | Means dragged very negative by weak-effect/low-dose conditions with ill-defined logFC R². | Report **medians** + stratify by effect size / dose (already noted in captions + modeling story); add an effect-size filter for the headline metric. |
| **Held-out-line: genotype conditioning hurts** | 🔴 | Phase 2b done (94 conds, deeper data): R²(mean) of unseen A549 recovered to **0.88**, but genotype conditioning *degraded* R²(logFC) — baseline median −0.49, cluster −0.79, continuous −1.46 (continuous beats baseline on only 14% of drugs). | **Confirmed: bottleneck is line diversity, not the method** (→ A. #1). At 14 training lines the genotype→effect MLP overfits; the basal encoder already carries line identity. Fix = more genotypes (full 27 + DepMap panel), not more conditioning. |
| **Continuous model won't round-trip on reload** | 🟠 | `MutationEmbedding` is swapped into `covars_embeddings` post-construction; `cpa.CPA.load` rebuilds a plain `nn.Embedding`, so a reloaded continuous model loses the genotype mapping. | Phase 2b predicts in-memory (safe). For reuse: after load, re-swap `MutationEmbedding` and `load_state_dict` its weights; or save the module's `state_dict` separately. Document in the notebook. |
| **Few-shot helps, but magnitude remains weak** | 🟠 | Cross-line M2/M3 + Tahoe-15 all-target CV completed: mutation-aware beats free embedding on **58.2%** of 1,460 paired target-drug comparisons (2,920 model rows); median R²(logFC) remains negative. | Report medians + effect-size stratification (done in `sec2_tahoe_genotype`); tune disentanglement; DepMap genotype features. Tahoe-27 deferred. |
| **Tissue application** | ✅ resolved | Maynard V2 + 7-fold LOPO complete; pooled Pearson ΔX 0.3732; pooled-training V2 reference 0.1597; EMT program r = 0.8247; strict TH226 osimertinib Pearson 0.4155; Cell figures exported. | Manuscript package via `build_manuscript_assets.py`; alectinib/lorlatinib panel deferred. |
| **Tahoe-15 few-shot CV** | ✅ resolved | `tahoe15_fewshot_cv.csv` (14 targets, 2,920 rows); mutation win 58.2%. | `build_tahoe15_cv_report.py`, `sec2_tahoe_genotype`. |

## D. Methodology / reproducibility

| Issue | Sev | Detail | Solution |
|---|---|---|---|
| **Env drift captured separately** | 🟡 | The CPA research env needs packages beyond the package `pyproject.toml`. | `madrix/requirements_extra.txt` records the training/research extras from the local `cpa` conda env. |
| **Roadmap docs stale** | ✅ resolved | Current tutorial/status docs now point to the scripted `madrix/` workstream, Tahoe-15 all-target CV, and Maynard V2 + LOPO package. | Keep historical notebook guides labeled legacy; use `RESULTS_VERIFICATION.md` and `MANUSCRIPT_ASSETS_MANIFEST.json` as the current claim ledger. |
| **CPA edge-case bugs (recurring)** | 🟡 | `+` in drug names breaks perturbation parsing; empty/duplicate SMILES break the RDKit drug-embedding indexer; `seurat_v3` HVG needs `scikit-misc`. | All handled inline (sanitize `+`→`plus`, patch DMSO SMILES + drop empties, filter+`seurat` HVG). Collect into a short "known issues" note so future notebooks reuse the fixes. |
| **`run_rematerialize.py` not from-scratch** | 🟡 | Now points at the cached shards (post-hang fix), so it won't re-download on a clean machine. | Add a from-scratch path using per-file `hf_hub_download`; keep the cache-reprocess path as the fast option. |

## Priority order
1. **Manuscript assembly** — Cell figures (`build_cell_figures.py`), captions, `MANUSCRIPT_RESULTS_DRAFT.md`, LOPO/CV reports.
2. 🟠 **Improve effect-magnitude transfer on Tahoe-15** — tune disentanglement/adversarial weights; DepMap genotype features.
3. 🟠 **DepMap full-panel genotype join** — augment 30-driver binary vector with richer SNV/CNV features.
4. 🟡 **Deferred post-manuscript** — MoLFormer vs Morgan ablation; alectinib/lorlatinib tissue panel; Hallmark GSEA; Tahoe-27 retrieval.
