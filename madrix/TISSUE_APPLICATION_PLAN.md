# Tissue application plan — mutation-aware model on lung-tumor scRNA-seq (Maynard 2020)

> **Status note (2026-07-07).** Historical V1 tissue-application plan. The current tissue result package is Maynard V2 plus 7-fold LOPO validation; see `results/tissue_maynard_v2/`, `results/tissue_maynard_lopo/`, `PROJECT_REPORT.md`, and `RESULTS_VERIFICATION.md`.

Apply the Tahoe/sci-Plex-developed **mutation-aware chemCPA** to **patient lung-tumor scRNA-seq**, restricted to the malignant compartment and stratified by malignant cell type/state. The application is framed as few-shot tissue transfer: untreated/baseline malignant cells anchor the target domain, and genotype/driver context conditions predicted drug response.

## Decisions (locked)
- **Dataset:** Maynard et al. 2020 (Cell), *Therapy-Induced Evolution of Human Lung Cancer* — treatment timepoints give a validation handle.
- **Cell-type scope:** malignant epithelial cells, **stratified by cell state** (e.g., residual-disease alveolar-regenerative vs proliferative).

## Dataset facts (Maynard 2020)
- 30 patients, 49 biopsies; **~23,261 cells** → **3,754 cancer**, 13,431 immune, 4,249 stromal.
- Oncogenic drivers: **EGFR, ALK**. Therapies: **osimertinib (EGFR-i)**, **alectinib / crizotinib (ALK-i)**.
- States: **TN** (treatment-naïve) · **RD** (residual disease, responding) · **PD** (progressive, resistant).
- Raw: BioProject **PRJNA591860** (SRA). Processed counts + annotations: target the **Weizmann 3CA (Curated Cancer Cell Atlas)** or **CELLxGENE** version (malignant calls often pre-computed) to avoid re-processing FASTQs.

## ⚠️ Key constraint — thin malignant compartment
**Only ~3,754 cancer cells across 30 patients (~77/biopsy).** Too thin for per-patient precision screening. **Realistic unit = cohort/state level**, grouped by driver (EGFR vs ALK) × state (TN/RD/PD). The validation is a *population* comparison, not a per-cell prediction benchmark.

## The transfer recipe (from our own results)
Our Phase-1/2 finding is the playbook: a model that hasn't seen the target manifold is "line-locked" (fails), but **few-shot exposure to the target's untreated cells lets mutation-aware conditioning help**. Here, the patient's **TN malignant cells = the "controls"** that anchor the tissue manifold; the **driver genotype** (EGFR/ALK → mutation vector) conditions the response.

## Model input expected from the 15-line development phase
- Tahoe-trained mutation-aware model with MoLFormer drug embeddings.
- sci-Plex-supported chemical/dose response components.
- A tested few-shot protocol where target-domain controls are included during adaptation/training.
- Per-line performance report, so tissue predictions can be interpreted against the known cell-line transfer limits.

## Phased plan
- **T0 — Data & cell typing.** Acquire processed Maynard counts → QC → confirm/!derive cell types (inferCNV for malignant calls if not provided + canonical markers) → isolate malignant epithelial cells → sub-cluster into **cell states** (regenerative/proliferative/etc.). Build per-patient **driver-mutation vector** from clinical EGFR/ALK annotation, mapped into the model's 30-gene panel. Harmonize genes to the model's 5,000-HVG space (intersection + zero-fill).
- **T1 — Domain bridge.** Project TN malignant cells through the model; quantify the cell-line→tissue domain gap (basal reconstruction R²). Few-shot adapt using TN malignant cells as anchor (Phase-2 recipe).
- **T2 — Cell-type/state-specific application.** In-silico, genotype-conditioned drug response on malignant cells, **per malignant cell state/type**: (a) predict the patient's *actual* targeted drug (osimertinib for EGFR+, alectinib for ALK+); (b) broader in-silico screen ranking drugs per genotype/state; (c) compare predicted state-specific sensitivity across residual-disease, proliferative, EMT-like, hypoxic, and alveolar-regenerative programs where those states are present.
- **T3 — Validation.** For EGFR+/ALK+ patients: does the **predicted** targeted-drug effect on TN malignant cells align with the **observed** TN→RD transcriptional shift (direction/programs)? Biology checks: EGFR+ → predicted sensitive to osimertinib; resistance signatures at PD.

## Honest challenges
1. **Domain gap** cell line → primary tumor (basal manifold shift) — the central risk; mitigated by few-shot anchoring, but may still cap accuracy.
2. **Thin malignant cells** (3,754) → cohort/state-level only.
3. **Genotype mapping:** clinical EGFR/ALK → the 30-driver vector (sparse vs the cell-line panel); patient co-mutations largely unknown from scRNA-seq alone.
4. **Validation is indirect:** TN→RD transcriptional change ≠ a clean per-cell drug-response label; treat as directional/program-level evidence, not R² benchmarking.
5. **Drug overlap:** osimertinib/alectinib must be in (or embeddable via MoLFormer for) the model's drug space — check; MoLFormer makes unseen drugs embeddable by structure.

## Implemented pipeline

1. `download_maynard_3ca.py` discovers the Maynard row on 3CA Lung and downloads the data/meta-data archives; the current archives are retained under `datasets/tissue_maynard/` and extracted under `datasets/tissue_maynard/raw/`.
2. `prepare_maynard_tissue.py` converts the extracted 3CA matrix/metadata/genes into `datasets/tissue_maynard/maynard2020_3ca_raw.h5ad`.
3. `make_maynard_cpa_ready.py` harmonizes the tissue data to Tahoe's 5,000-gene order, creates pseudo-counts, standardizes patient/state fields, and maps EGFR/ALK into Tahoe's 30-driver mutation panel.
4. `run_maynard_tissue_v2_model.py` and `run_maynard_tissue_lopo_cv.py` are the canonical tissue pipelines (V2 + LOPO).

## Output
`datasets/tissue_maynard/` (raw and CPA-ready h5ad files) + `madrix/results/tissue_maynard_v2/` + `madrix/results/tissue_maynard_lopo/`.

## Status
- Pipeline scripts are implemented and run on the downloaded 3CA archives.
- Raw data imported: 19,777 cells x 26,577 genes.
- CPA-ready data created: 19,777 cells x 5,000 Tahoe genes, with 2,954 matched Tahoe genes.
- Malignant compartment: 3,184 cells; TN malignant controls: 633 cells; treated malignant validation cells: 2,517 cells.
- Maynard 3CA uses `treated_naive` rather than full TN/RD/PD labels; the pipeline maps naive to `TN` and treated samples to `TX`, with `TX` reserved from training.
- V1 tissue model dry-run passes with 432 patient/state/drug inference rows and zero non-TN leakage into training.
- V1 one-condition smoke training was used during development; generated smoke outputs were removed from the active results tree during the 2026-07 cleanup.
- Superseded for current claims by Maynard V2 pooled training and 7-fold LOPO validation (`results/tissue_maynard_v2/`, `results/tissue_maynard_lopo/`).
