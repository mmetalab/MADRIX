# CPA training plan — sci-Plex 3 (deep benchmark)

> **Status note (2026-07-07).** Historical sci-Plex training plan. The converged A549 run and current claims are now documented in `PROJECT_REPORT.md`, `RESULTS_VERIFICATION.md`, and `results/figures/RESULTS_INDEX.md`; use those files for current values and figure locations.

First real (converged) CPA training run for the lung-cancer perturbation project, on the deepest single-cell dataset we have. This is the powered baseline that validates the pipeline + evaluation metrics before the heavier Tahoe-100M mutation-aware extension.

## Why sci-Plex 3
Per the readiness assessment ([dataset_expression_cpa_readiness.md](../docs/tutorials/dataset_expression_cpa_readiness.md)): single-cell **raw counts**, 799,317 cells, **188 drugs × 4 doses**, 17,578 controls, ~1,036 cells/condition, 3 cell lines (A549 = lung, MCF7 = breast, K562 = leukemia). It is the established CPA / chemCPA benchmark → credible, comparable metrics. Already on disk: `datasets/SrivatsanTrapnell2020_sciplex3.h5ad` (2.4 GB).

## Scope decision (confirmed)
- **A549 (lung) only** — ~244,281 cells, ≤ the ~250k target, so no further subsample needed. Single cell line → **no categorical covariate** (`categorical_covariate_keys=[]`); conditioning is perturbation + dose.
- **~250k cells** = all A549.
- **CPU** (MacBook) for the first converged run — MPS is unusable for the NB loss (`aten::lgamma.out`).
- Drug conditioning: **MoLFormer 768-d embeddings** directly (not RDKit Morgan).

## MoLFormer integration (verified path — no fork)
CPA's `CPAModule(drug_embeddings=...)` ([cpa/_utils.py:143](../cpa/_utils.py)) accepts any `nn.Embedding`; it builds `pert_transformation = nn.Linear(embedding_dim, n_latent)`, so a 768-d embedding "just works". Procedure in the train notebook:
1. `setup_anndata(..., smiles_key='canonical_smiles')`.
2. Read the drug order from `pert_encoder` (build a throwaway model or access the registry).
3. For each drug in that order, embed its (standardized) SMILES with MoLFormer (`pooler_output`, ~150 drugs → seconds).
4. Build `nn.Embedding(n_perts, 768, padding_idx=0)` with weights `concat(zeros(1,768), molformer_matrix)`, `requires_grad=False`.
5. `model = cpa.CPA(adata, drug_embeddings=that_embedding, **ae_hparams)` (NOT `use_rdkit_embeddings`).
- SMILES in `adata.obs['canonical_smiles']` must be the **same standardized parent SMILES** used for the MoLFormer lookup → embed the A549 drugs fresh in-notebook to guarantee an exact match (avoids the salt/stereo mismatches handled in the drug pipeline).

## Folder layout (`madrix/`)
```
madrix/
  PLAN.md                      # this file
  configs/sciplex3_chemcpa.py  # ae_hparams + trainer_params
  notebooks/
    01_sciplex3_prep.ipynb     # build training AnnData (HVG, controls, dose, SMILES, DEGs, splits)
    02_train.ipynb             # CPU smoke test + GPU training entry
    03_evaluate.ipynb          # metric suite + figures
  results/
    metrics.csv, figures/      # evaluation outputs
  # checkpoints -> lightning_logs/sciplex3_chemcpa/ (gitignored)
```

## Phase A — Data preparation  → `01_sciplex3_prep.ipynb`
Produce `datasets/sciplex3_a549_cpa.h5ad` ready for `cpa.CPA.setup_anndata`:
1. Load `SrivatsanTrapnell2020_sciplex3.h5ad` (raw counts in `X`).
2. **HVG**: top 5,000 genes (`flavor='seurat_v3'` on counts) → keep counts in `layers['counts']`.
3. **obs fields**:
   - `perturbation` → `drug`; map `control` to a single control label.
   - `control` flag (1 for vehicle/control).
   - `dose_value` (nM) → `log_dose = log1p`.
   - `cell_line` (A549/MCF7/K562) covariate.
   - `canonical_smiles` — reuse the resolved SMILES from `datasets/drug_features/drug_table.parquet` (sci-Plex 3 rows, ~187 drugs); patch control to DMSO; **drop drugs without SMILES** (RDKit-unparseable) to avoid the embedding-index error we hit before.
   - `cov_drug` = `{cell_line}_{drug}`; `cov_drug_dose` if modeling dose explicitly.
4. **DEGs**: per `(cell_line, drug)` vs that line's control via `sc.tl.rank_genes_groups` → `adata.uns['rank_genes_groups_cov']` (top 50–200).
5. **Splits**: held-out **OOD drugs** (chemical extrapolation — the headline test): hold out ~12–15 diverse-MoA drugs across all lines; random 10% of the rest → valid; remainder → train. Save split in `obs['split']`.
6. Save `datasets/sciplex3_a549_cpa.h5ad`.

Decision points: 5k vs 2k HVG (5k matches the chemCPA benchmark); subsample cells for tractability (see Compute).

## Phase B — Pipeline validation (CPU)  → top of `02_train.ipynb`
- `cpa.CPA.setup_anndata(perturbation_key='drug', dosage_key='log_dose', control_group=<ctrl>, smiles_key='canonical_smiles', categorical_covariate_keys=['cell_line'], deg_uns_key='rank_genes_groups_cov', deg_uns_cat_key='cov_drug', is_count_data=True, max_comb_len=1)`.
- `max_epochs=3`, `use_gpu=False` smoke test on a subsample → confirm it runs end-to-end (reuses the fixes already proven in the lung Phase-1 notebook: SMILES sanitation, NB counts, MPS-off).

## Phase C — Full training (CPU)  → `02_train.ipynb`
- Converged run on **all ~244k A549 cells, CPU**: `max_epochs≈150`, `batch_size=512`, `early_stopping_patience=10`, `check_val_every_n_epoch=5`, `use_gpu=False`. Save to `lightning_logs/sciplex3_a549_molformer/`.
- **Wall-clock reality:** extrapolating from the lung Phase-1 smoke (~4 s/epoch at 6.7k cells), ~244k cells ≈ **~2–3 min/epoch on CPU** → with early stopping (~50–100 epochs) roughly **2–5 h**. Run as a long background job. If too slow, drop to ~100k cells (logged).
- `ae_hparams` / `trainer_params` from `configs/sciplex3_chemcpa.py` (seeded from the combosciplex_Rdkit benchmark config; larger `batch_size` for CPU throughput).

## Phase D — Evaluation  → `03_evaluate.ipynb`
Metric suite (the standard CPA evaluation, mirroring [combosciplex_Rdkit_embeddings.ipynb](../docs/tutorials/combosciplex_Rdkit_embeddings.ipynb)):
1. `model.predict()` → `obsm['CPA_pred']`.
2. **r²(mean)** and **r²(var)** on top-{10,20,50,all} DEGs per `(cell_line, drug, dose)` — predicted vs true (log space).
3. **r²(LFC)** — predicted vs true log-fold-change relative to control.
4. **Disentanglement** — `disnt_basal` / `disnt_after` from training history; latent UMAP (basal free of perturbation; final separated by drug).
5. **OOD** — the held-out-drug metrics broken out separately (headline generalization number).
6. **Per-cell-line breakdown**, with **A549 (lung)** reported explicitly; dose-response accuracy across the 4 doses.
7. Save `results/metrics.csv` + Nature-style figures in `results/figures/` (r² distributions, OOD vs train, latent UMAP, example DEG mean plots).

## Phase E — Ablation (optional)
Swap RDKit Morgan for the precomputed **MoLFormer** embeddings (`datasets/drug_features/molformer_embeddings.npy`) as the drug featurizer; compare OOD r². Requires feeding a custom drug-embedding table (small `cpa-tools` extension).

## Compute / env
- Env: `cpa` conda (Python 3.9, torch 2.0.0). Local = CPU only (MPS lacks `aten::lgamma.out` for NB). Real training on a CUDA box.
- Memory: 799k × 5k HVG sparse is fine to build; training memory scales with batch — subsample if the GPU is small.

## Success criteria
- Smoke test runs end-to-end with no errors.
- Converged training: validation `r2_mean` in the benchmark range (chemCPA sci-Plex 3 reaches ~0.8+ on DEGs); disentanglement improves over epochs.
- OOD held-out drugs: positive, interpretable `r2_mean_deg` / `r2_lfc_deg`; A549 lung metrics reported.

## Open questions (confirm before Phase C)
1. All 3 lines (recommended) vs A549-only?
2. Full 799k cells vs subsample (e.g. 250k) for the first converged run?
3. RDKit Morgan first (recommended) vs go straight to MoLFormer embeddings?
