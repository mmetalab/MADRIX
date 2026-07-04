# Project audit — datasets, figures, results: issues & solutions

Snapshot review of everything built so far (sci-Plex 3 + Tahoe scope). Severity: 🔴 blocks the science · 🟠 should fix · 🟡 hygiene.

## A. Datasets

| Issue | Sev | Detail | Solution |
|---|---|---|---|
| **Tahoe line diversity 15/27** | 🔴 | Re-materialization reached only 15 lung lines; the 12 others aren't in the sampled shards. The genotypic-axis test (held-out line) needs more training genotypes. | Targeted shard retrieval: stream `obs_metadata` to map missing lines → shard indices, then `hf_hub_download` those specific shards (per-file, with timeout — avoids the `snapshot_download` hang). |
| **Canonical Tahoe subset** | 🟠 | `tahoe_lung_full.h5ad` (33 MB, 15 lines × 3,000) is now the canonical modeling file. Older thin-subset notebooks/docs may still mention `tahoe_lung_subset_sub.h5ad`. | Treat `tahoe_lung_full.h5ad` as canonical; avoid using stale Phase-0/1/2 tutorial notebooks for current conclusions. |
| **Tahoe dose is constant** | 🟡 | `log_dose=0` for all Tahoe cells in canonical runs → dose axis untestable on Tahoe. | Parse real doses from `sample_metadata.drugname_drugconc` in materializer (deferred; not blocking manuscript). |
| **`snapshot_download` hangs** | 🟠 | Hung 38 min after downloading 122 shards (HF Hub connectivity). | Use `HF_HUB_OFFLINE=1` + reprocess cache (done), or per-file `hf_hub_download` for new shards. Documented in `run_rematerialize.py`. |
| **Shard cache 11 GB** | 🟡 | `datasets/tahoe_shards/` (122 shards) — large; gitignored. | Keep while iterating on Tahoe; delete when done (`rm -rf datasets/tahoe_shards`). |
| **sci-Plex 3: 1 drug dropped** | 🟡 | 187/188 drugs (one unresolved SMILES). | Negligible; could hand-map the one name if needed. |
| **Unused datasets in folder** | 🟡 | `Norman2019_*`, `kang_*`, `combosciplex_preprocessed` — not part of this scope. | Ignore (gitignored); note they're unrelated. |

## B. Figures

| Issue | Sev | Detail | Solution |
|---|---|---|---|
| **Phase-2 figure superseded** | 🟠 | `fig_phase2_mutaware_a549` is the **thin-data negative**; `fig_phase2b_continuous_a549` (deeper data, 3-way) is now the headline genotypic-axis figure and its caption flags the supersession. | Done — Phase 2b figure + caption written; old caption should add a "superseded (thin subset)" note (1-line). |
| **expr_features figs on stale data** | 🟡 | `figL1_tahoe_lung` and the gene-overlap (1,111 common genes) used the OLD 15-line/500-cell subset with pre-reduced 5k HVG (the intersection artifact). | Low priority (exploration, not model results). Regenerate on `tahoe_lung_full.h5ad` only if reused in a writeup. |
| **Figure provenance** | 🟡 | Current folders are intentionally separated: `datasets/exploration/` for scoped data exploration, `datasets/drug_features/` for drug/MoA exploration, `cpa_training/results/figures/` for modeling results. | `RESULTS_INDEX.md` is the authoritative model-figure index. |

## C. Results & model

| Issue | Sev | Detail | Solution |
|---|---|---|---|
| **Weak disentanglement** | 🔴 | Converged sci-Plex: `disnt_after`≈`disnt_basal`≈0.006 — the perturbed latent is barely drug-resolved; the AE optimizes reconstruction while the adversary is too weak. Likely contributes to negative weak-effect logFC. | Hyperparameter sweep: raise `reg_adv` (10→25–50), `pen_adv`, `n_epochs_adv_warmup`; consider `adv_steps>1`. Cheap to test on a subsample. |
| **Negative aggregate logFC means** | 🟠 | Means dragged very negative by weak-effect/low-dose conditions with ill-defined logFC R². | Report **medians** + stratify by effect size / dose (already noted in captions + modeling story); add an effect-size filter for the headline metric. |
| **Held-out-line: genotype conditioning hurts** | 🔴 | Phase 2b done (94 conds, deeper data): R²(mean) of unseen A549 recovered to **0.88**, but genotype conditioning *degraded* R²(logFC) — baseline median −0.49, cluster −0.79, continuous −1.46 (continuous beats baseline on only 14% of drugs). | **Confirmed: bottleneck is line diversity, not the method** (→ A. #1). At 14 training lines the genotype→effect MLP overfits; the basal encoder already carries line identity. Fix = more genotypes (full 27 + DepMap panel), not more conditioning. |
| **Continuous model won't round-trip on reload** | 🟠 | `MutationEmbedding` is swapped into `covars_embeddings` post-construction; `cpa.CPA.load` rebuilds a plain `nn.Embedding`, so a reloaded continuous model loses the genotype mapping. | Phase 2b predicts in-memory (safe). For reuse: after load, re-swap `MutationEmbedding` and `load_state_dict` its weights; or save the module's `state_dict` separately. Document in the notebook. |
| **Few-shot helps, but magnitude remains weak** | 🟠 | Cross-line M2/M3 + Tahoe-15 all-target CV completed: mutation-aware beats free embedding on **58.2%** of conditions (2,920 pairs); median R²(logFC) remains negative. | Report medians + effect-size stratification (done in `tahoe15_cv_figure`); tune disentanglement; DepMap genotype features. Tahoe-27 deferred. |
| **Tissue application** | ✅ resolved | Maynard V2 + 7-fold LOPO complete; pooled Pearson ΔX 0.37; EMT program r ≈ 0.83; Cell figures exported. | Manuscript package via `build_manuscript_assets.py`; alectinib/lorlatinib panel deferred. |
| **Tahoe-15 few-shot CV** | ✅ resolved | `tahoe15_fewshot_cv.csv` (14 targets, 2,920 rows); mutation win 58.2%. | `build_tahoe15_cv_report.py`, `tahoe15_cv_figure`. |

## D. Methodology / reproducibility

| Issue | Sev | Detail | Solution |
|---|---|---|---|
| **Env drift captured separately** | 🟡 | The CPA research env needs packages beyond the package `pyproject.toml`. | `cpa_training/requirements_extra.txt` records the training/research extras from the local `cpa` conda env. |
| **Roadmap doc stale** | 🟠 | `docs/tutorials/lung_cancer_mutation_aware.md` status predates the converged sci-Plex run, case study, and Phase 2/2b; doesn't mention `cpa_training/`. | Update the status snapshot + link the modeling story and `cpa_training/` workstream. |
| **CPA edge-case bugs (recurring)** | 🟡 | `+` in drug names breaks perturbation parsing; empty/duplicate SMILES break the RDKit drug-embedding indexer; `seurat_v3` HVG needs `scikit-misc`. | All handled inline (sanitize `+`→`plus`, patch DMSO SMILES + drop empties, filter+`seurat` HVG). Collect into a short "known issues" note so future notebooks reuse the fixes. |
| **`run_rematerialize.py` not from-scratch** | 🟡 | Now points at the cached shards (post-hang fix), so it won't re-download on a clean machine. | Add a from-scratch path using per-file `hf_hub_download`; keep the cache-reprocess path as the fast option. |

## Priority order
1. **Manuscript assembly** — Cell figures (`build_cell_figures.py`), captions, `MANUSCRIPT_RESULTS_DRAFT.md`, LOPO/CV reports.
2. 🟠 **Improve effect-magnitude transfer on Tahoe-15** — tune disentanglement/adversarial weights; DepMap genotype features.
3. 🟠 **DepMap full-panel genotype join** — augment 30-driver binary vector with richer SNV/CNV features.
4. 🟡 **Deferred post-manuscript** — MoLFormer vs Morgan ablation; alectinib/lorlatinib tissue panel; Hallmark GSEA; Tahoe-27 retrieval.
