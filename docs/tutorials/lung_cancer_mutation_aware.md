# Mutation-Aware Drug Response Model for Lung Cancer

> **Status note (2026-07-07).** This document is an older roadmap/tutorial. The current project state lives in `madrix/CURRENT_PROJECT_FRAME.md`, `madrix/TAHOE_RESULTS_PACK.md`, and `madrix/results/figures/RESULTS_INDEX.md`. Since this roadmap was written, sci-Plex 3 A549 converged, Tahoe was rematerialized to `tahoe_lung_full.h5ad`, zero-shot held-out-line genotype conditioning returned a robust negative, and the active mutation-aware frame pivoted to **few-shot cross-line transfer**.

## Goal

Train a conditional generative model that, given **(baseline transcriptomic state, somatic mutation profile, drug structure)**, predicts the post-perturbation transcriptome of a lung cancer cell. The aim is to generalize to **unseen mutational backgrounds** — not just unseen drugs — so the model can suggest drug responses for cell lines or patients it has never seen during training, conditioned on their driver mutations.

Backbone: [chemCPA](https://arxiv.org/abs/2204.13545) (the SMILES-aware extension of [CPA](https://www.embopress.org/doi/full/10.15252/msb.202211517)), as implemented in the `cpa-tools` package in this repo.

## Approach

```
            ┌── baseline expression x ─────────► encoder ──────────► z_basal
            │
input cell ─┤── drug d ─────► RDKit / ChemBERTa ──── d_emb ───────┐
            │                                                      │
            └── mutation vector m ∈ {0,1}^30 ─► MLP ── m_emb ─────┤
                                                                   │
                                                           sum (or concat) → z_perturbed
                                                                   │
                                                                   ▼
                                                            NB decoder ──► x̂
```

Key departure from stock CPA: the categorical `cell_line` covariate is **replaced** (Phase 2) by a continuous mutation feature vector `m`, derived per cell line from the NSCLC driver-gene panel.

## Datasets

Five candidate datasets were researched and adversarially verified — full detail, sources, and the corrected facts are in [lung_cancer_datasets_research.md](lung_cancer_datasets_research.md). Summary of roles for this project:

| Dataset | Lung lines | Mutation info | Train-suitable drugs | Role | Status |
|---|---|---|---|---|---|
| **Tahoe-100M** | **27 metadata lines; 15 materialized locally** | **bundled, driver-only** (`cell_line_metadata`) | **379** single-agent | **PRIMARY mutation/cross-line training** | canonical file: `datasets/tahoe_lung_full.h5ad` |
| **sci-Plex 3** | 1 (A549) | external DepMap join | **188** single-agent | chemical / dose-response benchmark | canonical file: `datasets/sciplex3_a549_cpa.h5ad` |
| **Maynard 2020 NSCLC scRNA-seq** | patient tumor states | clinical driver labels | targeted TKI panel / class proxies | tissue application and LOPO validation | canonical file: `datasets/tissue_maynard/maynard2020_cpa_ready_v2.h5ad` |
| **sci-Plex 2** | 1 (A549) | external DepMap join | **4** (7-pt dose) | out of current scope | not used |
| **combo-sciplex** | 1 (A549) | external DepMap join | **6** singles + 25 combos (1 µM only) | out of current scope | not used for IMPACT |
| **LINCS L1000 / CMap 2020** | ~8 NSCLC | external DepMap join | **~12,487** (bulk) | deferred external validation | not used |

Supporting data:

| Name | Role | Source | Status |
|---|---|---|---|
| **Tahoe `cell_line_metadata` driver columns** | Source of mutation feature `M` (no external download) | [HF: tahoebio/Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M) | loaded; `M` built |
| **RDKit drug embeddings** | Drug structural features | computed from `drug_metadata.canonical_smiles` | wired via `use_rdkit_embeddings=True` |
| **DepMap 25Q2** (`OmicsSomaticMutations` + `OmicsCNGene`) | Full-panel mutation/CN join for all non-Tahoe datasets; richer features if driver-only is too coarse | [DepMap portal](https://depmap.org/portal/data_page/?tab=allData) | deferred (Phase 2+) |
| *(Phase 5)* TCGA-LUAD/LUSC bulk RNA-seq + MAF | Patient-context transfer validation | [GDC](https://portal.gdc.cancer.gov/) | deferred |

**Key facts (verified):** only Tahoe (27) and LINCS (~8) have *multiple* lung lines → the rest are A549-only and cannot test cross-line mutation generalization. Only Tahoe **bundles** mutations; everything else needs a DepMap join keyed by name → Cellosaurus CVCL → DepMap ACH. Use **379 drugs** / **1,135 drug-dose** for Tahoe (not the "1,100/1,200" marketing figures); full Tahoe HF footprint is **~1.75 TB** (not 21 TB).

## Phases

### Phase 0 — Data exploration ✅ DONE

Notebook: [`lung_cancer_mutation_aware_phase0.ipynb`](lung_cancer_mutation_aware_phase0.ipynb)

- Identified 27 lung cell lines in Tahoe-100M.
- Built binary mutation feature matrix `M ∈ {0,1}^{27 × 30}` from Tahoe `Driver_Gene_Symbol`.
- Top drivers match NSCLC biology: TP53 (26/27), KRAS (21/27), CDKN2A (14/27), SMARCA4 (10/27), STK11 (10/27).
- Confirmed 17/30 panel genes are hit; all 27 lines carry ≥1 panel mutation.
- 200k-row streaming sample of `obs_metadata` confirmed lung lines are present with 95 distinct drugs and 1300+ (line, drug) combos.

### Phase 0b — Materialize the lung subset ✅ DONE / PARTIAL

Historical notebook plan: `lung_cancer_mutation_aware_phase0b_materialize.ipynb`

Current canonical output: `datasets/tahoe_lung_full.h5ad` (40,707 cells, 15/27 lung metadata lines, 5,000 HVG). The remaining 12 metadata lines were not verified in the local shard cache and are documented in `madrix/TAHOE_27LINE_AVAILABILITY.md`.

Historical materialization plan:
1. **Enumerate samples for our 27 cell lines** by streaming `obs_metadata` once (~100M rows, ~10–20 min). Build a `(sample → cell_line, drug, plate)` lookup, filtered to `Cell_ID_Cellosaur ∈ lung_target_ids`.
2. **Pull matching expression rows.** Two paths:
   - **(a) Stream `expression_data`** end-to-end, keep rows where `cell_line_id ∈ lung_target_ids`, accumulate sparse CSR. Slow but no full-shard downloads.
   - **(b) Shard-snapshot**: identify which parquet shards contain lung samples (via the sample lookup), `huggingface_hub.snapshot_download(allow_patterns=[...])` only those, filter, concatenate. Faster wall-clock, much more disk used during processing.
   Recommendation: start with (a) for cleanliness.
3. **Decode gene token IDs** to symbols using `gene_metadata` (`token_id` ↔ `gene_symbol` / `ensembl_id`).
4. **Assemble AnnData**:
   - `X`: sparse counts (float32 CSR), `n_obs ≈ 10M × n_vars ≈ 25k`.
   - `obs`: `cell_line_id`, `cell_name`, `drug`, `plate`, `sample`, `canonical_smiles`, `pubchem_cid`, `moa-fine`.
   - `var`: `gene_symbol`, `ensembl_id`, `token_id`.
   - `obsm['mutation_features']`: per-cell broadcast of `M[cell_name]` — 30-d binary vector.
5. **Save** the historical full-lung subset h5ad. That large subset was not retained in the current workspace; current analyses use `datasets/tahoe_lung_full.h5ad`.

Historical decision points before Phase 0b:
- **Subsample first?** A 1% subset (~100k cells) is enough to debug Phase 1 in hours, not days, on the Mac. Recommend.
- **Gene-set selection.** Full ~25k genes vs. HVG-filtered top 5k (as the combosciplex tutorial does). HVG = much faster, slight info loss.

### Phase 0c — Drug embeddings ✅ DONE / UPDATED

MoLFormer embeddings are the current primary drug representation; drug/MOA metadata and embeddings live under `datasets/drug_features/` and `madrix/results/molformer_*_cache.npz`. Morgan/RDKit ablation is deferred.

### Phase 1 — chemCPA baseline ✅ DONE

Historical notebook plan: `lung_cancer_mutation_aware_phase1_baseline.ipynb`

Mirror [`combosciplex_Rdkit_embeddings.ipynb`](combosciplex_Rdkit_embeddings.ipynb) with Tahoe lung subset:
- `perturbation_key='drug'`, `smiles_key='canonical_smiles'`, `categorical_covariate_keys=['cell_line_id']`.
- Split: held-out drugs (5–10 OOD compounds with diverse MoA).
- Validate: r² on top-DEGs, LFC correlation — same metrics as the combosciplex tutorial.

Purpose: confirm the data pipeline + chemCPA settings work end-to-end before swapping in mutation conditioning.

### Phase 2 — Mutation-aware ✅ DONE / NEGATIVE ZERO-SHOT

Historical notebook plan: `lung_cancer_mutation_aware_phase2.ipynb`

Two paths in order of complexity:
- **(a) Quick path.** k-means on rows of `M` → 4–6 mutational phenotype clusters → use cluster ID as a categorical covariate, drop `cell_line_id`. Zero changes to `cpa-tools`.
- **(b) Proper path.** Fork `cpa-tools` to add a continuous-covariate slot in `cpa._module.CPAModule`. Feed the 30-d `m` vector through an MLP encoder before summing with the basal latent. ~50–100 LOC change.

Run (a) first; if metrics are comparable to Phase 1, the mutation signal is at least as informative as the line ID. Then run (b) and check if it beats (a).

### Phase 3 — Held-out cell line OOD ✅ DONE

Same data + Phase 2 model, but split = held-out **cell line**. Result: zero-shot held-out-line effect prediction remains negative and genotype conditioning hurts relative to the no-genotype baseline at 15 lines. The tractable regime is few-shot target-control transfer, not pure genotype-only extrapolation.

### Phase 4 — multi-dataset augmentation + dose-response ✅ PARTIAL

Bring in sci-Plex 3 A549 for the chemical/dose axis. sci-Plex 2 and combo-sciplex are out of the current IMPACT scope.

Harmonization required first (see "Combined-dataset harmonization" below). Inference goal: predict dose-response in any of the 27 Tahoe lung lines from its `M` vector.

### Phase 5 — Tissue application ✅ DONE; LINCS deferred

Maynard 2020 tumor scRNA-seq V2 and 7-fold LOPO validation are complete. LINCS/TCGA remain deferred external-validation ideas, not current manuscript evidence.

## Combined-dataset harmonization

Required before any multi-dataset phase (4+). Full rationale in [lung_cancer_datasets_research.md](lung_cancer_datasets_research.md).

- **Gene IDs** — canonical key = **Ensembl** (pin one release, e.g. 110). Tahoe `token_id → ensembl_id`; scPerturb h5ads already Ensembl; LINCS Entrez → Ensembl via HGNC (flag 978 measured vs ~11k inferred). Co-train on the intersection; mask the loss to landmarks when LINCS is in.
- **Drugs** — dedup by **InChIKey** (RDKit-canonical SMILES, pinned RDKit version) in a single `drug_registry.parquet`. Tahoe/combo bundle SMILES; sci-Plex 3 via Selleck→PubChem; LINCS via `compoundinfo_beta`.
- **Mutations** — `cell_line_genotype.parquet`, one row per CVCL: Tahoe driver list + **DepMap 25Q2** full-panel one-hot (curated lung-driver set) + CN log2. Map name → CVCL → ACH for non-Tahoe datasets. **Apply the LINCS Cellosaurus-ID corrections** (H2073→CVCL_1521, H1819→CVCL_1497, H2110→CVCL_1530) before joining. Harmonization target: **driver-gene one-hot**.

## Status snapshot

- DONE: sci-Plex 3 A549 converged with MoLFormer drug embeddings; OOD-drug logFC R² median is positive and the case-study figures are built.
- DONE: Tahoe was rematerialized to `datasets/tahoe_lung_full.h5ad` (40,707 cells x 5,000 HVG, 15/27 lung lines).
- DONE: zero-shot held-out A549 with baseline/cluster/continuous genotype conditioning returned a robust negative for effect prediction; line diversity is the bottleneck.
- DONE: four-target cross-line few-shot transfer M1-M3 completed. The pilot showed 71% wins and 82% line-recovery, but it is superseded for headline claims by the all-target CV.
- DONE: all-target Tahoe-15 few-shot CV completed (`madrix/results/tahoe15_fewshot_cv.csv`): 14 evaluable targets, 2,920 model rows, 1,460 paired target-drug comparisons, mutation-aware win rate 58.2%, median Δ R2 logFC +0.15.
- DONE: Maynard 2020 tissue application and 7-fold LOPO validation completed. LOPO pooled driver/state/class median Pearson ΔX is 0.3732 versus 0.1597 in pooled training; strict TH226 osimertinib Pearson ΔX is 0.4155.
- CURRENT NEXT: improve Tahoe effect-magnitude transfer with richer genotype features and effect-size/disentanglement tuning. Tahoe-27 retrieval remains a background audit rather than a blocker.

## Open decision points

1. **Train-time mutation representation.** Binary (current `M`), mechanism-typed (split into `_GoF` / `_LoF` columns), or zygosity-weighted? Defer until Phase 1 baseline is in.
2. **Held-out-line strategy for Phase 3.** Hold out one mutation cluster (k-means group), or hold out lines with a specific actionable driver (e.g. EGFR-mut)? The latter is the more clinically meaningful test.
3. **Compute target.** Local Mac CPU is fine for Phase 0b/0c and debugging Phase 1 on a subsample. Full training of Phase 1+ on 10M cells will need a CUDA box (an RTX A6000 ran the original combosciplex notebook in ~9 h, per the captured logs).
4. **Gene representation.** Tahoe ships `gene_symbol` + `ensembl_id` + integer `token_id`. Sci-Plex 3 uses Ensembl. Intersection over union — go with intersection on Ensembl IDs.

## Compute / infra considerations

- **Conda env**: `/opt/miniconda3/envs/cpa` (Python 3.9.23, torch 2.0.0, scvi-tools, scanpy 1.10.3, anndata 0.9.2, datasets 2.21.0, huggingface_hub 0.36.2). Registered as Jupyter kernel `cpa`.
- **Mac M-series**: torch 2.0.0's MPS backend lacks `aten::lgamma.out` — NB loss fails on MPS. Train with `use_gpu=False` (CPU) locally, or move to a CUDA box for real training. See [`combosciplex.ipynb`](combosciplex.ipynb) for the workaround.
- **Disk**: lung subset = ~5–10 GB; plan storage.
- **`lightning_logs/` is `.gitignore`d** — checkpoints don't leak into git.

## References

- **Dataset research (this project)** — [lung_cancer_datasets_research.md](lung_cancer_datasets_research.md) — verified comparison of all 5 candidate datasets.
- chemCPA — [Hetzel et al., ICLR 2023](https://arxiv.org/abs/2204.13545)
- CPA — [Lotfollahi et al., Mol Syst Biol 2023](https://www.embopress.org/doi/full/10.15252/msb.202211517)
- Tahoe-100M — [tahoebio on HuggingFace](https://huggingface.co/datasets/tahoebio/Tahoe-100M); [bioRxiv 2025.02.20.639398](https://www.biorxiv.org/content/10.1101/2025.02.20.639398v1)
- sci-Plex 2 & 3 — [Srivatsan et al., Science 2020](https://www.science.org/doi/10.1126/science.aax6234); harmonized via [scPerturb on Zenodo](https://zenodo.org/records/13350497)
- combo-sciplex — [Lotfollahi et al., MSB 2023](https://www.embopress.org/doi/full/10.15252/msb.202211517); [GEO GSE206741](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206741)
- LINCS L1000 / CMap 2020 — [CLUE.io](https://clue.io/releases/data-dashboard); [Subramanian et al., Cell 2017](https://www.cell.com/cell/fulltext/S0092-8674(17)31309-0)
- DepMap — [portal](https://depmap.org/portal/)
- In-repo tutorials this project draws on: [combosciplex.ipynb](combosciplex.ipynb), [combosciplex_Rdkit_embeddings.ipynb](combosciplex_Rdkit_embeddings.ipynb)
