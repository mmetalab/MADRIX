# Mutation-aware chemCPA on Tahoe-100M — results pack

A complete, self-contained record of the **genotypic-axis** experiment: can a chemCPA model predict an **unseen lung cancer cell line's** drug responses from its **mutation profile**? Covers the data, the model, the training, the evaluation, and the (honest) result. The companion **chemical-axis** story (sci-Plex 3 A549, OOD-drug) lives in [`../docs/tutorials/modeling_story_sciplex_tahoe.md`](../docs/tutorials/modeling_story_sciplex_tahoe.md).

**TL;DR.** The mutation-aware story has two regimes. **(1) Zero-shot held-out-line fails** (§5–§6): genotype conditioning does not improve, and degrades, prediction of a line with *no* perturbation data — the basal encoder already carries line identity and 14 genotypes are too few. **(2) Few-shot cross-line transfer works *relatively*** (§5c): give the model the new line's *control* cells + genotype, and all-target Tahoe-15 CV shows **mutation-aware conditioning beats a free cell-line embedding in 58.2% of 1,460 paired target-drug comparisons** (2,920 model-condition rows; median Δ R²_logFC = +0.15). The earlier four-target pilot was stronger (71% wins; all 4 target lines) and remains useful for the A549 regime-flip interpretation, but the all-target CV is the canonical headline. Predictions land in the **correct line's** region of the response landscape in the four-line M3 pilot (82% line recovery). **Caveat:** absolute effect-*magnitude* transfer is still weak (median R²(logFC) < 0) — structure right, magnitude needs more genotypes/data. **The recurring bottleneck is line diversity, not the conditioning machinery.**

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

## 2. Data — composition & mutation context

`datasets/tahoe_lung_full.h5ad` — **40,707 cells × 5,000 HVG, 15 lung lines, 379 drugs, 516 DMSO controls**, 30-d driver-mutation vector/line.

- **13/15** lines at the 3,000-cell cap; A549 (red) held out in zero-shot pilots.
- Driver-mutation matrix and dataset composition: `datasets/exploration/dataset_summary.csv`, `datasets/exploration/primary/fig_E1_mutation_oncoprint.pdf`.
- Expression UMAP: **the 15 lines separate into distinct clusters** → cell-line identity is already strongly encoded in the basal transcriptome. *This is why an explicit genotype covariate turns out redundant.*
- **379** drugs, median ~19 cells/drug (modest per-condition depth).

Built by `run_rematerialize.py` from 122 cached Tahoe shards, then patched with Tahoe `sample_metadata` dose values (`results/tahoe_dose_patch_qc.json`). Caveat: 15 of 27 lung lines are materialized.

---

## 3. Model & canonical evaluation

chemCPA (`cpa-tools`, NB likelihood) with MoLFormer drug embeddings and `MutationEmbedding` for genotype (`madrix/mutation_embedding.py`). **Canonical cross-line evaluation:** `run_tahoe15_fewshot_cv.py` → `results/tahoe15_fewshot_cv.csv` → `results/figures/main/sec2_tahoe_genotype`.

Held-out-line zero-shot experiments (Phase 2/2b notebooks and pilot CSVs) were removed during 2026-07-08 cleanup; the tractable regime is **few-shot** transfer with target-line controls.

---

## 4. Per-line models — the in-line chemical axis — supplementary per-line figure

![T3-perline](results/figures/supplementary/sec2_supp_perline.png)

To isolate *where* the difficulty lives, we trained **one chemCPA per line** (no covariate, MoLFormer drugs), each holding out ~20% of its own drugs (chemical-blind). 14 of 15 lines (NCI-H460 skipped — 0 controls), 283 held-out conditions.

- **Reconstruction (a):** strong and uniform — median R²(mean) **0.924** (0.83–0.98).
- **Effect (b):** **10/14 lines positive**; A549 best (**+0.674**), several 0.32–0.40; 4 lines fail (SW 1271, NCI-H661, NCI-H2122, NCI-H596).
- **(c)** failure is only *weakly* tied to control depth — 2 thin lines fail, but NCI-H661/SW 1271 fail *despite* ample controls → partly line-specific difficulty.
- **(d) The headline contrast:** **same line A549, two regimes** — line **seen** (per-line, OOD drug): R²(logFC) **+0.67**; line **unseen** (held-out-line): **−0.49**. Seeing the line during training **flips the sign**.

**This pins the problem.** The chemical axis *works per line* even on thin Tahoe data; the unsolved part is specifically **cell-blind transfer to an unseen genotype** (§5). The cost of per-line models: no parameter sharing, and **no ability to predict an unseen line** (the 4 thin/hard lines would benefit from borrowing strength). Figure + caption: `results/figures/supplementary/sec2_supp_perline` · CSV: `results/perline_ood_drug.csv`.

## 5c. Cross-line transfer — when mutation-awareness finally helps (Figures M1–M3)

A different paradigm from held-out-line: instead of zero-shot genotype synthesis, **train on line(s) and test on another line** ("Unseen cell line" in the literature), framed as mutation-aware. Plan: [`CROSSLINE_TRANSFER_PLAN.md`](CROSSLINE_TRANSFER_PLAN.md).

**Phase 1 — single-source transfer matrix (Figure M1).** Train one model per source line, predict every other line (196 pairs). **Single-source models are line-locked:** in-line R²(mean) 0.922, but off-diagonal **transfer of the drug *effect* collapses** (R²(logFC) median −5.4; the heatmap is diagonal-only). Baseline *expression* transfers partially (R²(mean) 0.24) via basal similarity. **Genotype similarity does NOT predict transfer** (Spearman R²(mean) vs Hamming distance ρ = −0.11, p = 0.13) — even A549→A-427 twins fail. → motivates a multi-source model. (`results/transfer_matrix.csv`, `sec2_supp_transfer_matrix`.)

**Phase 2 — few-shot multi-source, mutation-aware (Figure M2 / main CV).** One model per target line with that line's **controls only** in the training split; predict held-out drug cells. Arms: **free** cell-line embedding vs **mutation-aware** (`MutationEmbedding`). Canonical result: `results/tahoe15_fewshot_cv.csv` — mutation-aware wins **58.2%** of 1,460 paired comparisons; median Δ R²_logFC = **+0.15**. (`sec2_supp_fewshot_mutation`, `sec2_tahoe_genotype`.)

**Figure M3 — response-landscape representation (ΔX UMAP).** Historical pilot only (`fig_M3_response_landscape`, removed 2026-07-08). Each point = one (line, drug) response vector ΔX. **(a)** True responses form **tight per-line clusters** — drug response is strongly cell-line-specific. **(b)** Genotype clusters do **not** organize the landscape (cluster members scattered) — consistent with M1's rejected similarity hypothesis. **(c–d)** The few-shot mutation model's predictions land in the **correct line's** region: **82% nearest-true-neighbor line recovery vs 7% chance** (HOP62/NCI-H23 100%, A549 90%, NCI-H1792 39%). So the model gets the *structure* right (which line's response a prediction resembles), even where absolute magnitude (M2) is modest. (`results/m3_deltaX.npz`.)

## 6. Interpretation

0. **Cross-line is the tractable framing:** held-out-line *zero-shot* genotype synthesis fails (§5/§6.2), but **few-shot** transfer with mutation conditioning *helps* (§5c) — give the model the new line's unperturbed cells and genotype, and it predicts drug effects better than a free embedding.
1. **Deeper data fixed the thin-data failure** — unseen-line *reconstruction* (R² mean) went 0.30 → 0.88.
2. **Explicit genotype conditioning hurts held-out-line generalization**, and the more expressive continuous MLP hurts most (14 % > baseline). It even lowers in-sample fit (Fig T2 b/c).
3. **Why:** with only **14 training genotypes**, the genotype→effect MLP overfits the seen lines and extrapolates badly to A549, while the **basal encoder already encodes line identity** (Fig T1c). The added embedding is redundant and injects extrapolation bias.
4. **Therefore the bottleneck is genotype/context coverage and effect-magnitude modeling, not the CPA plumbing.** Tahoe-15 all-target few-shot transfer is characterized; the active path is richer genotype features and better effect-size calibration. Full 27-line retrieval remains a background audit rather than the blocking next step.

A clean negative is still a result: it tells us *where* the next investment must go.

---

## 7. Limitations

- **Line-diversity ceiling (headline):** 15 of 27 lung lines. The continuous-mutation map can't generalize from 14 training genotypes.
- **Cross-line *effect magnitude* still weak:** even in the best (few-shot) setting, median R²(logFC) is negative (only 14% of conditions > 0) — the model gets the *structure* right (82% line recovery, M3) but not the magnitude.
- **Tahoe dose axis is present but underused:** `tahoe_lung_full.h5ad` now has parsed `dose_value`/`log_dose`, but the current cross-line claims remain drug-level rather than a dedicated Tahoe dose-response benchmark.
- **Continuous/mutation model doesn't round-trip** through `cpa.CPA.load` (swap is post-construction; predicts in-memory).
- **CPU compute:** ~20–40 min/model; multi-line scaling wants GPU.

---

## 8. Next levers (priority order)

1. **Effect-magnitude improvement** — add Pearson/logFC Pearson, effect-size-stratified metrics, and tune disentanglement/adversarial weights to reduce weak-effect collapse.
2. **DepMap full-panel genotypes for the 15 lines** — replace/augment the 30-driver one-hot with richer SNV/CNV features before adding more model complexity.
3. **Tahoe dose-aware analysis** — now that sample-metadata doses are parsed, test whether dose-stratified Tahoe conditions improve effect-magnitude modeling.
4. **sci-Plex 3 integration** — use sci-Plex A549 as the high-depth chemical/dose benchmark and optional drug/dose pretraining source.
5. **Tissue application follow-up** — refine the completed LOPO tissue analysis with expanded clinical TKI vocabulary.
6. **Tahoe 27-line retrieval** — keep as a background audit; do not block active model development on it.

---

## 9. Artifacts

| Item | Path |
|---|---|
| Data | `datasets/tahoe_lung_full.h5ad` (canonical) |
| Materializer | `madrix/run_rematerialize.py` |
| Continuous genotype module | `madrix/mutation_embedding.py` |
| Training notebook (held-out-line) | removed 2026-07-08; use `run_tahoe15_fewshot_cv.py` |
| Per-line script (in-line OOD-drug) | `madrix/run_perline.py` |
| **Cross-line scripts** | `run_transfer_matrix.py` (M1), `run_tahoe15_fewshot_cv.py` (all-target CV), `run_M3_latent.py` (M3 pilot) |
| **Cross-line plan** | `madrix/CROSSLINE_TRANSFER_PLAN.md` |
| Metrics | `perline_ood_drug.csv` (per-line); `transfer_matrix.csv` (M1); `tahoe15_fewshot_cv.csv` (all-target CV); `m3_deltaX.npz` (M3 pilot) |
| Figures (per-line) | `sec2_supp_perline` |
| Figures (cross-line) | `sec2_tahoe_genotype`, `sec2_supp_transfer_matrix`, `sec2_supp_fewshot_mutation` |

Env: `cpa` conda (Python 3.9, torch 2.0, scvi-tools, transformers 4.45, scanpy 1.10). All figures Nature-styled (Arial, 300-dpi PNG + editable PDF).
