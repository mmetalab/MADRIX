# Project status — lung cancer mutation-aware CPA

> **Status note (2026-07-08).** Story-driven status for the active IMPACT analysis. Ongoing work is logged in [`PROJECT_LOG.md`](PROJECT_LOG.md).

**Central question:** Can we predict lung-cancer drug responses in a way that is chemically generalizable, genotype-aware across cell lines, and biologically interpretable in patient tumors?

Last updated: 2026-07-08 · Verified metrics: [`RESULTS_VERIFICATION.md`](RESULTS_VERIFICATION.md)

---

## Biological story (three acts)

```mermaid
flowchart LR
    subgraph act1 [Act 1 — Chemistry]
        SciPlex[sci-Plex A549]
        UnseenDrug[Unseen drug from structure]
        Rank[Effect ranking]
    end
    subgraph act2 [Act 2 — Genotype]
        Tahoe[Tahoe-15 lines]
        PerLine[Per-line OOD models]
        MutEmbed[MutationEmbedding few-shot]
    end
    subgraph act3 [Act 3 — Patients]
        Maynard[Maynard scRNA-seq]
        LOPO[LOPO validation]
        Programs[Gene programs]
    end
    SciPlex --> UnseenDrug --> Rank
    Tahoe --> PerLine --> MutEmbed
    Maynard --> LOPO --> Programs
    Rank --> MutEmbed
    MutEmbed --> Programs
```

### Act 1 — Drug structure predicts transcriptional response (cell line)

**Dataset:** `datasets/sciplex3_a549_cpa.h5ad` (243k A549 cells, 188 drugs, MoLFormer embeddings)

**Biological claim:** A single lung adenocarcinoma background (A549) is enough to learn a **chemical axis** — the model ranks unseen drugs by perturbation strength and generalizes to held-out HDAC inhibitors with mechanism-aligned transcriptional programs.

| Evidence | Value | Biology |
|----------|------:|---------|
| OOD logFC R² median (top-20 DEG) | **0.5599** | Strong-signature unseen drugs are predictable |
| OOD effect-magnitude Pearson r | **0.9668** | In-silico screen preserves drug ordering |
| Pracinostat @ 10 µM (OOD HDAC) | **0.9630** | Top held-out epigenetic responder |
| Dacinostat @ 10 µM (OOD HDAC) | **0.9333** | Independent OOD HDAC class member |
| Givinostat @ 10 µM (OOD HDAC) | **0.8617** | Deep-dive case study (`fig_cs2`) |

**Case-study threads:** `sec1_supp_leaderboard` (24 lung-relevant MoA classes) · OOD HDAC exemplars (Pracinostat, Dacinostat, Givinostat) · `fig_cs4` counterfactual screen (r = 0.9668).

**Figure:** `results/figures/main/sec1_sciplex_chemistry` · **Data:** `results/metrics.csv`, `results/sciplex_ood_screen.csv`

---

### Act 2 — Genotype-conditioned models work on the target line

**Dataset:** `datasets/tahoe_lung_full.h5ad` (15 lung lines, 379 drugs, 30-driver mutation panel)

**Biological claim:** Drug response is **line-specific**. When a model is trained (or few-shot conditioned) on a target line's DMSO anchor, held-out drugs are predictable; **mutation embedding** further improves prediction vs a free line lookup on that same line.

| Evidence | Value | Biology |
|----------|------:|---------|
| Per-line OOD drugs positive (median logFC R²) | **10/14 lines** | Chemical axis works line-by-line |
| A549 per-line OOD median logFC R² | **0.674** | Strongest line-specific model |
| Few-shot mutation win rate | **58.2%** | Genotype conditioning helps more often than not |
| Median ΔR² logFC (mutation − free) | **+0.1498** | Relative gain on target-line held-out drugs |

**Line case studies:**
- **A549 (KRAS-mut NSCLC):** best per-line OOD performance; largest few-shot mutation gain.
- **SHP-77:** strongest few-shot mutation benefit among evaluable targets.
- **NCI-H23:** positive per-line OOD (0.394); illustrates line-specific (not uniform) few-shot gains.

**Interpretation for the story:** The tractable clinical analogue is **"given untreated cells from a tumor, predict drug effects using driver context on that patient's background"** — exactly the tissue pipeline in Act 3. Single-source cross-line transfer is out of scope (supplementary `sec2_supp_transfer_matrix` only).

**Figure:** `results/figures/main/sec2_tahoe_genotype` · **Data:** `results/tahoe15_fewshot_cv.csv`, `results/perline_ood_drug.csv`

---

### Act 3 — Patient tumor scRNA-seq validates at program and state level

**Dataset:** `datasets/tissue_maynard/maynard2020_cpa_ready_v2.h5ad` (7 evaluable patients, malignant states, driver labels)

**Biological claim:** Treatment-naïve malignant cells from a patient anchor predictions; leave-one-patient-out (LOPO) validation shows concordance at **pathway/program** resolution — not single-cell ground truth, but biologically meaningful drug–state relationships.

**Beat 1 — Cohort characterization (Fig 4):** conventional scRNA-seq views — cell-type UMAP, patient and malignant-state UMAPs, marker dotplot, program-score violins, treatment-status context.

**Beat 2 — LOPO validation (Fig 5–6):** per-patient Pearson ΔX, EMT pred–obs scatter (r = 0.8247), state-stratified heatmaps, TH226 osimertinib gene overlap; driver × state predictions (Fig 6).

| Evidence | Value | Biology |
|----------|------:|---------|
| LOPO pooled Pearson ΔX | **0.3732** | Patient holdout beats pooled training reference (0.1597) |
| EMT program pred–obs r (driver-matched) | **0.8247** | EMT remodeling trackable under LOPO |
| TH226 osimertinib strict Pearson ΔX | **0.4155** | EGFR-mutant patient + TKI concordance |
| TH248 Respiration best Pearson ΔX | **0.5342** | State-specific drug ranking |

**Case-study threads (panel-linked):**
- **Fig 4B/C:** patient and malignant-state landscape across 7 evaluable tumors.
- **Fig 5B:** EMT program concordance (strongest validation signal).
- **Fig 5C/D:** TH248 state-stratified EGFR-TKI validation; TH226 osimertinib shared downregulated genes.
- **ALK (TH231):** class-matched TKIs as proxies (alectinib/lorlatinib deferred).

**Figures:** `sec3a_maynard_cohort`, `sec3b_maynard_lopo`, `sec3c_maynard_driver` in `results/figures/main/`

---

## What is working (headline package)

1. **End-to-end story chain** — chemistry (sci-Plex) → per-line / few-shot genotype conditioning (Tahoe) → patient program validation (Maynard LOPO).
2. **Mechanism-aligned case studies** — OOD HDAC class (Pracinostat, Dacinostat, Givinostat), A549/SHP-77 line models, driver-matched TKIs, EMT programs.
3. **Reproducible artifact bundle** — six main figures, supplementary re-exports, CSV claim tables, `verify_results_snapshot.py`.
4. **`MutationEmbedding`** — enables genotype conditioning without forking core CPA (`mutation_embedding.py`).

---

## Scope boundaries (not failures — design choices)

| Boundary | Implication for the story |
|----------|---------------------------|
| Few-shot on target line, not zero-shot unseen line | Matches clinical setting: anchor on patient untreated cells |
| Single-source transfer (supplementary only) | Off-diagonal logFC R² median −5.4224; not the main claim |
| Program/state claims in tissue | Appropriate for scRNA-seq drug-response inference |
| 15/27 Tahoe lines | Sufficient for scoped manuscript; expansion deferred |
| 30 binary drivers | Interpretable panel; DepMap enrichment is next step |
| `MutationEmbedding` post-hoc swap | Works in-session; reload workflow still needed |

Engineering caveats: [`PROJECT_AUDIT.md`](PROJECT_AUDIT.md). Removed legacy artifacts: [`LEGACY_INDEX.md`](LEGACY_INDEX.md).

---

## Manuscript figure map

| Fig | Story beat | File |
|-----|------------|------|
| 1 | Model + three axes | `sec0_architecture` |
| 2 | Unseen drugs work (chemistry) | `sec1_sciplex_chemistry` |
| 3 | Per-line + few-shot genotype (cell lines) | `sec2_tahoe_genotype` |
| 4 | Patient cohort scRNA-seq | `sec3a_maynard_cohort` |
| 5 | LOPO validates programs | `sec3b_maynard_lopo` |
| 6 | Driver × state biology | `sec3c_maynard_driver` |

Full index: [`results/figures/RESULTS_INDEX.md`](results/figures/RESULTS_INDEX.md)

**Primary figure artifacts (panel-first):** standalone panels under [`results/figures/panels/`](results/figures/panels/) — 25 panels with per-panel captions; assemble composite figures manually for submission.

Build panels: `python madrix/figures/panels_v2/build_all_panels.py`

---

## Story-driven next steps

| Step | Rationale |
|------|-----------|
| **DepMap genotype panel** | Richer SNV/CNV features → stronger Act 2 genotype story |
| **Hallmark GSEA on LOPO genes** | Name pathways behind EMT/respiration concordance (Act 3) |
| **Clinical TKI panel** | Direct ALK inhibitor validation |
| **Tahoe-27 expansion** | More genotype diversity for line-specific claims |

Log progress in [`PROJECT_LOG.md`](PROJECT_LOG.md).

---

## Reproducibility

```bash
python madrix/verify_results_snapshot.py
python madrix/build_manuscript_assets.py
python madrix/build_cell_figures.py
```

---

## Document map

| Read this for… | File |
|----------------|------|
| **Biological story + status (start here)** | **This file** |
| Ongoing progress log | [`PROJECT_LOG.md`](PROJECT_LOG.md) |
| Removed legacy artifacts | [`LEGACY_INDEX.md`](LEGACY_INDEX.md) |
| Verified headline numbers | [`RESULTS_VERIFICATION.md`](RESULTS_VERIFICATION.md) |
| Figure gallery | [`PROJECT_REPORT.md`](PROJECT_REPORT.md) |
| Modeling narrative | [`docs/tutorials/modeling_story_sciplex_tahoe.md`](../docs/tutorials/modeling_story_sciplex_tahoe.md) |
| Tahoe deep dive | [`TAHOE_RESULTS_PACK.md`](TAHOE_RESULTS_PACK.md) |
| Tissue LOPO | [`results/tissue_maynard_lopo/MAYNARD_LOPO_CV_REPORT.md`](results/tissue_maynard_lopo/MAYNARD_LOPO_CV_REPORT.md) |
