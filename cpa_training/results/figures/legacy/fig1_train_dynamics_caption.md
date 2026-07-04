# Figure 1 — chemCPA training dynamics (sci-Plex 3 A549, MoLFormer)

**Files:** `fig1_train_dynamics.pdf` / `.png`
**Order:** Figure 1 of 3 (training → [Figure 2 accuracy] → [Figure 3 latent])
**Dataset:** sci-Plex 3, A549 only · **Model:** chemCPA (NB) + MoLFormer 768-d drug embeddings

## Caption
**chemCPA training dynamics on sci-Plex 3 A549 with MoLFormer drug embeddings.**
(**a**) Negative-binomial reconstruction loss (train vs validation) per epoch.
(**b**) Validation R² of predicted per-condition mean and variance expression.
(**c**) Disentanglement by kNN-purity: `disnt_basal` (perturbation recoverability from the basal latent — *lower is better*; the basal state should be drug-free) vs `disnt_after` (from the perturbed latent — should be higher, capturing drug identity).
(**d**) Adversarial classifier accuracy at predicting the drug from the basal latent — *low = the basal state is successfully stripped of drug identity*.

## Detailed workflow
1. **Input** — `datasets/sciplex3_a549_cpa.h5ad` (243,373 A549 cells × 5,000 HVG, raw counts in `layers['counts']`), built by `01_sciplex3_prep.ipynb`.
2. **Setup** — `cpa.CPA.setup_anndata(perturbation_key='drug', dosage_key='log_dose', control_group='control', smiles_key='canonical_smiles', is_count_data=True, categorical_covariate_keys=[], deg_uns_key='rank_genes_groups_cov', deg_uns_cat_key='cov_drug', max_comb_len=1)`. No covariate (single cell line).
3. **Drug embedding** — a throwaway `cpa.CPA` exposes `pert_encoder` (drug order) and `pert_smiles_map`; each drug's standardized SMILES is embedded with MoLFormer (`DeepChem/MoLFormer-c3-1.1B`, `pooler_output`, 768-d). Vectors are assembled into an `nn.Embedding(n_perts, 768, padding_idx=0)` (row 0 = pad), `requires_grad=False`, and passed as `cpa.CPA(..., drug_embeddings=emb)` → CPA builds a `Linear(768 → n_latent)` projection.
4. **Training** — `model.train(plan_kwargs=trainer_params, ...)`; `model.epoch_history` logs per-epoch `recon_loss`, `r2_mean`, `r2_var`, `disnt_basal`, `disnt_after`, `acc_perts` for `mode ∈ {train, valid}` (see `cpa/_task.py`). The checkpoint selector is `cpa_metric = r2_mean + 0.5·r2_var + e^(disnt_after − disnt_basal)`.
5. **Plotting** — split `epoch_history` by `mode`; panel a plots train+valid `recon_loss`; b plots valid `r2_mean`/`r2_var` (ylim 0–1); c plots valid `disnt_basal`/`disnt_after`; d plots train `acc_perts`. matplotlib, Arial, despined, panel letters; exported 300-dpi PNG + editable PDF.

## How to read it
Healthy training: recon loss ↓ and plateaus; `r2_mean` → high; `disnt_basal` stays low while `disnt_after` ≥ it (positive gap); adversary `acc_perts` near chance (≈1/n_drugs). A rising `disnt_basal` or high adversary accuracy would indicate leakage of drug identity into the basal latent.

## Results (converged Phase-C model)
**How:** full A549 dataset (243,373 cells; train 206,425 / valid 22,936 / ood 14,012), MoLFormer drug embeddings, CPU, batch 512; early stopping ended training at **epoch 119** (~3.3 h). Curves from `history.csv`.

**What we observe:**
- **Reconstruction converges to the benchmark.** NB loss fell 534 → 413 (train) and plateaued at 411 (valid), no train/valid gap. Validation **R²(mean) = 0.869** (0.72 → 0.87 train), **R²(var) = 0.394** — on par with published chemCPA sci-Plex 3.
- **Basal latent stays drug-free.** `disnt_basal` low (0.006) and the adversary's drug accuracy stayed near chance (0.026 vs 1/188 ≈ 0.005) — z_basal carries little drug identity.
- **Disentanglement gap stays small.** `disnt_after` (0.0065) barely exceeds `disnt_basal` (0.0056) even at convergence — the perturbed latent is only weakly drug-resolved. This is the main limitation: the autoencoder optimizes reconstruction strongly while the perturbation/adversarial signal is comparatively weak (see Figs 2–3).

**Takeaway:** the model reconstructs A549 expression at benchmark accuracy, but the **weak disentanglement** foreshadows the variable log-fold-change performance in Figure 2 — strengthening the perturbation/adversarial terms (`reg_adv`, `n_epochs_adv_warmup`) is the clear next tuning step.

## Status
**Converged Phase-C model** (`lightning_logs/sciplex3_a549_molformer`, epoch 119). Final figures.

## Provenance
`cpa_training/notebooks/03_evaluate.ipynb` (Figure 1 cell). Config: `cpa_training/configs/sciplex3_chemcpa.py`.
