# Gene-expression readiness for CPA — per-dataset assessment

> **Status note (2026-07-07).** This is a historical candidate-dataset audit. The current IMPACT manuscript scope is sci-Plex 3 A549, Tahoe-100M lung full, and Maynard V2/LOPO; sci-Plex 2, combo-sciplex, LINCS, and the old Tahoe thin subset are out-of-scope or deferred. Use [`../../madrix/CURRENT_PROJECT_FRAME.md`](../../madrix/CURRENT_PROJECT_FRAME.md) and [`../../madrix/RESULTS_VERIFICATION.md`](../../madrix/RESULTS_VERIFICATION.md) for current claims.

Companion report to [dataset_expression_cpa_readiness.ipynb](dataset_expression_cpa_readiness.ipynb), which inspects each dataset's actual expression matrix. This summarizes whether each satisfies CPA's gene-expression requirements for **development** (training chemCPA on lung perturbations) and **mutation-aware extension** (conditioning on genotype to generalize across cell lines).

## What CPA needs from the expression data

1. **Single-cell resolution** — CPA reconstructs single-cell counts with a per-cell latent; bulk/pseudo-bulk violates the generative model.
2. **Raw counts** in `X` or `layers['counts']` — `is_count_data=True` uses an NB/ZINB likelihood (integers). Continuous data forces `recon_loss='gauss'` and abandons the count model.
3. **Defined gene set with Ensembl IDs** — harmonization is on Ensembl; genes must be measured, not imputed.
4. **Control/vehicle cells per line** — basal learning + `rank_genes_groups` DE reference.
5. **Dose** (`dosage_key`) — CPA models continuous dose-response.
6. **Enough cells per (line × drug × dose)**.
7. **Multiple cell lines with genotype diversity** — *extension only*; the mutation covariate must vary.

## Scorecard (measured from the actual matrices)

| Dataset | Modality | Counts | Genes (measured) | Lung lines | Controls | Doses | Median cells/cond | Dev | Mut-aware ext |
|---|---|---|---|---|---|---|---|---|---|
| **Tahoe-100M** | single-cell | ✅ `X`+`counts` | 62,710 full / 5k HVG | **27** | DMSO_TF ✅ | ~3 (full) | high (full) | **YES** | **YES** |
| **sci-Plex 3** | single-cell | ✅ `X` integer | 110,983 | 1 (A549) | 17,578 ✅ | 4 (+0) | 1,036 | **YES** | NO (1 lung line) |
| **sci-Plex 2** | single-cell | ✅ `X` integer | 58,347 | 1 (A549) | 529 ✅ | 7-pt | 5,530 | **YES** | NO (1 lung line) |
| **combo-sciplex** | single-cell | ✅ `layers['counts']` (X is log-norm) | 5,000 HVG | 1 (A549) | 1,451 ✅ | **1 only** | 1,963 | YES* | NO (1 lung line) |
| **LINCS L1000** | **bulk** ❌ | ❌ z-scored signatures | 12,328 (**only 978 measured**) | ~8 NSCLC | n/a | dose+time | n/a | **NO** (bulk) | external only |

\* combo-sciplex is single-dose (1 µM) → its dose-response head is uninformative; it's the combinatorial benchmark, not a dose/chemistry driver.

*(Notebook scorecard shows the small Tahoe 5-shard subsample numbers — 6,061 cells, 8 controls — which understate the full atlas. The full `expression_data` is raw counts, 62,710 genes, 27 lung lines, ~10M lung cells; Phase-0b/1 already augment controls per line.)*

## Verdicts

### Development — 4 of 5 fit the default NB count model; LINCS fits a *separate* Gaussian model
- **Tahoe-100M, sci-Plex 3, sci-Plex 2, combo-sciplex** are single-cell with raw counts (in `X` or `layers['counts']`), controls, and dose → drop straight into `cpa.CPA.setup_anndata(is_count_data=True)` with the NB decoder (`recon_loss='nb'`).
- **LINCS L1000 *can* be modeled by CPA — but not the same way.** It **can** be loaded as an AnnData and trained with `recon_loss='gauss'` (Level-5 data is continuous, moderated **z-scores** that go negative, so the NB count likelihood is impossible — use the Gaussian one). The **978 landmark genes are a fine, information-rich feature set** — gene count is not the problem; in fact you should keep only those 978 and drop the ~11k imputed genes (deterministic functions of the landmarks, no independent signal). What LINCS **cannot** do is **share one model with the single-cell count datasets**: a single decoder can't emit both NB counts and Gaussian z-scores, the value scales differ (counts vs z-scores), the gene spaces barely overlap (978 vs ~5k HVG), and it is consensus bulk rather than per-cell. Valid roles: a **stand-alone Gaussian CPA on LINCS**, **drug/SMILES-encoder pretraining** on its ~12k compounds, or **external validation** — just not concatenated into the same training batch as Tahoe/sci-Plex.

### Mutation-aware extension — only Tahoe qualifies
- **Tahoe-100M** is the sole dataset with multi-line genotype diversity (27 lung lines + bundled driver mutations) → the mutation covariate actually varies.
- **sci-Plex 2/3 and combo-sciplex are A549-only** → constant genotype; they refine chemistry/dose and anchor cross-dataset calibration (A549 overlaps Tahoe) but cannot test cross-line mutation generalization.
- **LINCS** has ~8 NSCLC lines but bulk modality → usable only as an external genotype-transfer check, never in the single-cell training loop.

## Practical implications

- **Primary training corpus = Tahoe-100M** (development *and* extension). The Phase 0b/1/2/3 notebooks already build on it.
- **sci-Plex 3** = best single-cell augmentation: 110k-gene raw counts, 4-point dose ladder, 189 drugs, A549 anchor → fine-tune / cross-calibrate.
- **sci-Plex 2** = dose-curve unit test (dense 7-point, 4 MoAs).
- **combo-sciplex** = combinatorial OOD benchmark (`max_comb_len=2`).
- **LINCS** = drug-encoder pretraining + external validation only.

### Gene harmonization (for any joint single-cell use)
Intersect on **Ensembl IDs**: Tahoe `token_id → ensembl_id`; sci-Plex 2/3 and combo already carry Ensembl. Pin one Ensembl release, HVG-select (~5k) on the single-cell union. If LINCS is ever brought in for transfer, restrict to its 978 measured landmark genes and mask the reconstruction loss accordingly.

## Bottom line
Four datasets clear the bar for CPA **development** with the default NB count model; **only Tahoe-100M** also clears the **mutation-aware extension** (multi-line genotypes). **LINCS L1000 is not unusable** — it can run as a *stand-alone* Gaussian-likelihood CPA on its 978 landmark genes (978 is a fine feature set, not a deficiency) — but it **cannot be co-trained in the same model** as the single-cell count datasets (different likelihood, scale, gene space, and granularity), so it belongs in a separate model / encoder-pretraining / external-validation role.
