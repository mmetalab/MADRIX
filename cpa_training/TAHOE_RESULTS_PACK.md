# Mutation-aware chemCPA on Tahoe-100M — results pack

A complete, self-contained record of the **genotypic-axis** experiment: can a chemCPA model predict an **unseen lung cancer cell line's** drug responses from its **mutation profile**? Covers the data, the model, the training, the evaluation, and the (honest) result. The companion **chemical-axis** story (sci-Plex 3 A549, OOD-drug) lives in [`../docs/tutorials/modeling_story_sciplex_tahoe.md`](../docs/tutorials/modeling_story_sciplex_tahoe.md).

**TL;DR.** The mutation-aware story has two regimes. **(1) Zero-shot held-out-line fails** (§5–§6): genotype conditioning does not improve, and degrades, prediction of a line with *no* perturbation data — the basal encoder already carries line identity and 14 genotypes are too few. **(2) Few-shot cross-line transfer works *relatively*** (§5c): give the model the new line's *control* cells + genotype, and **mutation-aware conditioning beats a free cell-line embedding on 71% of conditions and all 4 test lines**, flipping A549 from −0.98 (zero-shot, harmful) to +0.29 (few-shot, helpful). Predictions land in the **correct line's** region of the response landscape (82% line recovery, M3). **Caveat:** absolute effect-*magnitude* transfer is still weak (median R²(logFC) < 0) — structure right, magnitude needs more genotypes/data. **The recurring bottleneck is line diversity, not the conditioning machinery.**

---

## 1. Question & design

Hold out an **entire cell line** (A549, KRAS+STK11 NSCLC) and predict its 379-drug responses from the other 14 lines — the **Unseen-cell-line / cell-blind** split (much harder than held-out-drug, because the encoder never saw A549). Three models, identical except the genotype-conditioning path, all with MoLFormer drug embeddings:

| Model | Genotype path | Idea |
|---|---|---|
| **baseline** | none | basal encoder is the only source of line identity |
| **cluster** | categorical k-means cluster covariate | A549 → cluster of its training-line neighbours |
| **continuous** | `MutationEmbedding`: per-line latent = MLP(30-d mutation vector) | held-out line still gets a genotype-derived embedding via `MLP(M[A549])` |

The continuous model is the thesis: a learned genotype→latent map should **transfer** to a line it never trained on, because that line still has a mutation vector.

---

## 2. Data — Figure T1

![T1](results/figures/fig_tahoe_T1_overview.png)

`datasets/tahoe_lung_full.h5ad` — **40,707 cells × 5,000 HVG, 15 lung lines, 379 drugs, 516 DMSO controls**, 30-d driver-mutation vector/line.

- **(a)** 13/15 lines at the 3,000-cell cap; A549 (red) held out.
- **(b)** Driver-mutation matrix — the genotype diversity the continuous model tries to exploit.
- **(c)** Expression UMAP: **the 15 lines separate into distinct clusters** → cell-line identity is already strongly encoded in the basal transcriptome. *This is why an explicit genotype covariate turns out redundant.*
- **(d)** 379 drugs, median ~19 cells/drug (modest per-condition depth).

Built by `run_rematerialize.py` from 122 cached Tahoe shards. Caveats: 15 of 27 lung lines; `log_dose` constant (dose axis untestable). Full caption: [`fig_tahoe_T1_overview_caption.md`](results/figures/fig_tahoe_T1_overview_caption.md).

---

## 3. Model & training setup

chemCPA (`cpa-tools`, NB likelihood). Basal encoder → `z_basal`; **+ MoLFormer(SMILES)·dose** + **genotype embedding** → NB decoder. Two custom paths injected **without forking the core**:
- **Drug axis** — each drug's standardized SMILES → MoLFormer `pooler_output` (768-d) → `nn.Embedding` passed as `cpa.CPA(drug_embeddings=...)`; CPA adds a learned `Linear(768→n_latent)`.
- **Genotype axis** — the `cell_name` covariate's `nn.Embedding` is swapped for `MutationEmbedding` (`cpa_training/mutation_embedding.py`): `embedding(line) = MLP(M[line])`. A held-out line still has a genotype row, so `MLP(M[A549])` is a transferable embedding. (The swap is post-construction, so the continuous model predicts **in-memory** — it does not round-trip through `cpa.CPA.load`.)

**Training:** 100 epochs, CPU; drug names sanitized (`+`→`plus`); A549 assigned the `ood` split. Wall-clock 26 / 36 / 41 min (baseline / cluster / continuous). Notebook: `notebooks/06_mutation_continuous.ipynb`.

---

## 4. Training dynamics — Figure T2

![T2](results/figures/fig_tahoe_T2_training.png)

Per-epoch training-set metrics for the three models:
- **(a) Recon loss (NB)** — all converge to ~the same value; conditioning doesn't change overall reconstruction.
- **(b) R²(mean)** — **baseline highest (~0.72)** > cluster (~0.66) > continuous (~0.65), *on the training set itself*.
- **(c) R²(var)** — gap is starker: 0.47 / 0.20 / 0.04.
- **(d) Adversary drug-accuracy** — all near chance (1/379) → **basal latent is drug-free**; the disentanglement adversary works on the chemical axis in every model.

**Read:** the drug-conditioning machinery is healthy (d), but **adding a genotype covariate lowers fit even in-sample** (b, c) — it consumes capacity without payoff. This foreshadows the held-out result. Full caption: [`fig_tahoe_T2_training_caption.md`](results/figures/fig_tahoe_T2_training_caption.md).

---

## 5. Evaluation — Figure T3

![T3](results/figures/fig_phase2b_continuous_a549.png)

Held-out A549, **94 conditions**, top-20 DEG, predicted in-memory. Metric = per-condition R² of predicted vs true mean (`r2_mean`) and log-fold-change vs DMSO (`r2_lfc`); report **medians** (a weak-effect tail makes logFC-R² means ill-defined).

| Model | R²(mean) median | R²(logFC) median | beats baseline (per-drug) |
|---|---|---|---|
| **baseline** (no genotype) | **0.878** | **−0.485** | — |
| cluster (k-means) | 0.845 | −0.786 | — |
| continuous (`MutationEmbedding`) | 0.788 | **−1.460** | **14 %** |

- **(a)** R²(mean): unseen-line reconstruction is **strong** (0.88) — but baseline is highest.
- **(b)** R²(logFC): **effect prediction stays negative** for a held-out line, and genotype conditioning makes it **worse**; continuous worst.
- **(c)** Per-drug scatter: continuous beats baseline on only **14 %** of drugs (cloud below parity).

For contrast, the **superseded thin-data run** (`mutaware_a549.csv`, 500 cells/line): baseline R²(mean) 0.30 / R²(logFC) −8.8; mutation-aware −0.24 / −18.3. **Deeper data lifted reconstruction ~3× and moved genotype conditioning from catastrophic to merely worse-than-baseline.** Full caption: [`fig_phase2b_continuous_a549_caption.md`](results/figures/fig_phase2b_continuous_a549_caption.md).

---

## 5b. Per-line models — the in-line chemical axis (control experiment) — Figure T3-perline

![T3-perline](results/figures/fig_tahoe_T3_perline.png)

To isolate *where* the difficulty lives, we trained **one chemCPA per line** (no covariate, MoLFormer drugs), each holding out ~20% of its own drugs (chemical-blind). 14 of 15 lines (NCI-H460 skipped — 0 controls), 283 held-out conditions.

- **Reconstruction (a):** strong and uniform — median R²(mean) **0.924** (0.83–0.98).
- **Effect (b):** **10/14 lines positive**; A549 best (**+0.674**), several 0.32–0.40; 4 lines fail (SW 1271, NCI-H661, NCI-H2122, NCI-H596).
- **(c)** failure is only *weakly* tied to control depth — 2 thin lines fail, but NCI-H661/SW 1271 fail *despite* ample controls → partly line-specific difficulty.
- **(d) The headline contrast:** **same line A549, two regimes** — line **seen** (per-line, OOD drug): R²(logFC) **+0.67**; line **unseen** (held-out-line): **−0.49**. Seeing the line during training **flips the sign**.

**This pins the problem.** The chemical axis *works per line* even on thin Tahoe data; the unsolved part is specifically **cell-blind transfer to an unseen genotype** (§5). The cost of per-line models: no parameter sharing, and **no ability to predict an unseen line** (the 4 thin/hard lines would benefit from borrowing strength). Figure + caption: `results/figures/fig_tahoe_T3_perline` · CSV: `results/perline_ood_drug.csv`.

## 5c. Cross-line transfer — when mutation-awareness finally helps (Figures M1–M3)

A different paradigm from held-out-line: instead of zero-shot genotype synthesis, **train on line(s) and test on another line** ("Unseen cell line" in the literature), framed as mutation-aware. Plan: [`CROSSLINE_TRANSFER_PLAN.md`](CROSSLINE_TRANSFER_PLAN.md).

**Phase 1 — single-source transfer matrix (Figure M1).** Train one model per source line, predict every other line (196 pairs). **Single-source models are line-locked:** in-line R²(mean) 0.922, but off-diagonal **transfer of the drug *effect* collapses** (R²(logFC) median −5.4; the heatmap is diagonal-only). Baseline *expression* transfers partially (R²(mean) 0.24) via basal similarity. **Genotype similarity does NOT predict transfer** (Spearman R²(mean) vs Hamming distance ρ = −0.11, p = 0.13) — even A549→A-427 twins fail. → motivates a multi-source model. (`results/transfer_matrix.csv`, `fig_M1_transfer_matrix`.)

**Phase 2 — few-shot multi-source, mutation-aware (Figure M2).** One model on 10 source lines (full) + 4 test lines' **controls only**; predict the 4 test lines' held-out drug cells (375 conditions). Arms: **free** cell-line embedding vs **mutation-aware** (`MutationEmbedding`).

| | R²(mean) | R²(logFC) | mutation>free |
|---|---|---|---|
| free | 0.810 | −1.339 | — |
| **mutation** | 0.819 | **−1.071** | **71% of conditions** |

**Mutation-aware beats free on all 4 test lines and 71% of conditions** — the *reverse* of the zero-shot Phase-2b result. On A549 the mutation effect **flips with regime**: ΔR²(logFC) = **−0.98 (zero-shot, harmful) → +0.29 (few-shot, helpful)**. The two ingredients genotype needs: (1) the AE must already model the target's basal manifold (few-shot controls provide this — single-source can't), and (2) a shared genotype→response map. **Honest caveat:** *absolute* effect transfer is still weak — median R²(logFC) negative, only 14% of conditions > 0 — so genotype helps *relatively*; cross-line effect prediction is improved, not solved, at 14 lines. (`results/phase2_fewshot.csv`, `fig_M2_fewshot_mutation`.)

**Figure M3 — response-landscape representation (ΔX UMAP).** Each point = one (line, drug) response vector ΔX. **(a)** True responses form **tight per-line clusters** — drug response is strongly cell-line-specific. **(b)** Genotype clusters do **not** organize the landscape (cluster members scattered) — consistent with M1's rejected similarity hypothesis. **(c–d)** The few-shot mutation model's predictions land in the **correct line's** region: **82% nearest-true-neighbor line recovery vs 7% chance** (HOP62/NCI-H23 100%, A549 90%, NCI-H1792 39%). So the model gets the *structure* right (which line's response a prediction resembles), even where absolute magnitude (M2) is modest. (`results/m3_deltaX.npz`, `fig_M3_response_landscape`.)

## 6. Interpretation

0. **Cross-line is the tractable framing:** held-out-line *zero-shot* genotype synthesis fails (§5/§6.2), but **few-shot** transfer with mutation conditioning *helps* (§5c) — give the model the new line's unperturbed cells and genotype, and it predicts drug effects better than a free embedding.
1. **Deeper data fixed the thin-data failure** — unseen-line *reconstruction* (R² mean) went 0.30 → 0.88.
2. **Explicit genotype conditioning hurts held-out-line generalization**, and the more expressive continuous MLP hurts most (14 % > baseline). It even lowers in-sample fit (Fig T2 b/c).
3. **Why:** with only **14 training genotypes**, the genotype→effect MLP overfits the seen lines and extrapolates badly to A549, while the **basal encoder already encodes line identity** (Fig T1c). The added embedding is redundant and injects extrapolation bias.
4. **Therefore the bottleneck is genotype/context coverage, not the CPA plumbing.** The active path is to fully characterize Tahoe-15 with all-target few-shot transfer and richer genotype features; full 27-line retrieval remains a background audit rather than the blocking next step.

A clean negative is still a result: it tells us *where* the next investment must go.

---

## 7. Limitations

- **Line-diversity ceiling (headline):** 15 of 27 lung lines. The continuous-mutation map can't generalize from 14 training genotypes.
- **Cross-line *effect magnitude* still weak:** even in the best (few-shot) setting, median R²(logFC) is negative (only 14% of conditions > 0) — the model gets the *structure* right (82% line recovery, M3) but not the magnitude.
- **No dose axis on Tahoe:** `log_dose` constant in this materialization.
- **Continuous/mutation model doesn't round-trip** through `cpa.CPA.load` (swap is post-construction; predicts in-memory).
- **CPU compute:** ~20–40 min/model; multi-line scaling wants GPU.

---

## 8. Next levers (priority order)

1. **Full Tahoe-15 benchmark** — report per-line OOD-drug performance, leave-one-line-out transfer, and few-shot mutation-aware transfer for every evaluable line. Current four-line few-shot result should become an all-target-line cross-validation.
2. **Effect-magnitude improvement** — add Pearson/logFC Pearson, effect-size-stratified metrics, and tune disentanglement/adversarial weights to reduce weak-effect collapse.
3. **DepMap full-panel genotypes for the 15 lines** — replace/augment the 30-driver one-hot with richer SNV/CNV features before adding more model complexity.
4. **Real Tahoe dose parsing** from `sample_metadata.drugname_drugconc` — restore the dose axis where possible.
5. **sci-Plex 3 integration** — use sci-Plex A549 as the high-depth chemical/dose benchmark and optional drug/dose pretraining source.
6. **Tissue application** — apply the few-shot protocol to malignant cell states in lung-cancer scRNA-seq after the Tahoe-15 report is stable.
7. **Tahoe 27-line retrieval** — keep as a background audit; do not block active model development on it.

---

## 9. Artifacts

| Item | Path |
|---|---|
| Data | `datasets/tahoe_lung_full.h5ad` (canonical) |
| Materializer | `cpa_training/run_rematerialize.py` |
| Continuous genotype module | `cpa_training/mutation_embedding.py` |
| Training notebook (held-out-line) | `cpa_training/notebooks/06_mutation_continuous.ipynb` |
| Per-line script (in-line OOD-drug) | `cpa_training/run_perline.py` |
| **Cross-line scripts** | `run_transfer_matrix.py` (M1), `run_phase2_fewshot.py` (M2), `run_M3_latent.py` (M3) |
| **Cross-line plan** | `cpa_training/CROSSLINE_TRANSFER_PLAN.md` |
| Checkpoints | `lightning_logs/lung_p2b_{baseline,cluster,continuous}/`; `perline_*/`; `p2fs_free/` |
| Metrics | `phase2b_a549.csv` (held-out-line); `perline_ood_drug.csv` (per-line); `transfer_matrix.csv` (M1); `phase2_fewshot.csv` (M2); `m3_deltaX.npz` (M3) |
| Figures (held-out/per-line) | `fig_tahoe_T1_overview`, `fig_tahoe_T2_training`, `fig_phase2b_continuous_a549`, `fig_tahoe_T3_perline` |
| Figures (cross-line) | `fig_M1_transfer_matrix`, `fig_M2_fewshot_mutation`, `fig_M3_response_landscape` (+ `_caption.md` each) |

Env: `cpa` conda (Python 3.9, torch 2.0, scvi-tools, transformers 4.45, scanpy 1.10). All figures Nature-styled (Arial, 300-dpi PNG + editable PDF).
