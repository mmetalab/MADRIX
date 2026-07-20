#!/usr/bin/env python3
"""Emit Cell-style caption markdown files for each main/ figure export."""

from __future__ import annotations

import argparse
import json
import pathlib

from figure_registry import MAIN_DIR, MAIN_STEMS

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_MAIN_DIR = MAIN_DIR
DEFAULT_STEMS = list(MAIN_STEMS)

CAPTIONS: dict[str, str] = {
    "sec0_architecture": """# Figure 1 — mutation-aware chemCPA overview

**Files:** `sec0_architecture.pdf` / `.png` / `.tiff`
**Section:** §0 Overview · **Order:** Figure 1 of 6
**Model:** chemCPA (NB decoder) + MoLFormer drug embeddings + MutationEmbedding

## Caption
**Mutation-aware compositional perturbation autoencoder for lung cancer drug response.**
(**A**) Three training data axes: sci-Plex 3 A549 chemical perturbation (243,373 cells, 5,000 HVGs), Tahoe lung cell-line compendium (40,707 cells, 15 lines), and Maynard 2020 patient tumor scRNA-seq (19,777 cells, 633 treatment-naïve malignant controls across 7 patients).
(**B**) Model architecture: basal count encoder → latent *z*; MoLFormer SMILES+dose conditioning; mutation/context embedding on genotype and malignant state; negative-binomial decoder predicting perturbed counts and ΔX = log1p(pred) − log1p(basal).
(**C**) Evaluation regimes mapped to main figures: unseen-drug generalization on sci-Plex (§1), per-line OOD and few-shot cross-line CV on Tahoe-15 (§2), and patient tumor-context/tissue validation (§3a–c).

## Provenance
`madrix/figures/sec0_architecture.py`. Dataset dimensions from `datasets/exploration/dataset_summary.csv`; tissue QC counts from `maynard_v2_annotation_qc.json`.
""",
    "sec1_sciplex_chemistry": """# Figure 2 — sci-Plex 3 A549 unseen-drug generalization

**Files:** `sec1_sciplex_chemistry.pdf` / `.png` / `.tiff`
**Section:** §1 Chemistry · **Order:** Figure 2 of 6
**Dataset:** sci-Plex 3, A549 only · **Model:** chemCPA + MoLFormer 768-d embeddings

## Caption
**Reconstruction and out-of-distribution generalization of chemCPA on sci-Plex 3 A549.**
Per (drug, dose) condition, R² on top-20 differentially expressed genes in log1p space.
(**A**) Median log-fold-change R² by split (train / valid / OOD held-out drugs). OOD median **0.5599**.
(**B**) Median mean-expression R² by split (benchmark-level reconstruction).
(**C**) OOD HDAC exemplars at 10 µM: Pracinostat (logFC R² **0.9630**), Dacinostat (**0.9333**), Givinostat (**0.8617**).
(**D**) In-silico OOD effect-magnitude screen: Pearson **r = 0.9668** between true and predicted mean |logFC| across 12 held-out drugs (`sciplex_ood_screen.csv`).

## Provenance
`madrix/figures/sec1_sciplex_chemistry.py`; metrics from `madrix/results/metrics.csv`; case-study numbers from `sec1_supp_leaderboard`, `sec1_supp_ood_screen` captions.
""",
    "sec2_tahoe_genotype": """# Figure 3 — Tahoe-15 per-line and few-shot genotype conditioning

**Files:** `sec2_tahoe_genotype.pdf` / `.png` / `.tiff`
**Section:** §2 Genotype · **Order:** Figure 3 of 6
**Dataset:** Tahoe lung, 15 lines (14 evaluable targets) · **Model:** mutation-aware chemCPA

## Caption
**Line-specific OOD-drug prediction and few-shot genotype conditioning on Tahoe lung cell lines.**
(**A**) Per-line held-out-drug models: median logFC R² by line (**10/14** positive; A549 **0.674** highlighted).
(**B**) Few-shot cross-validation: free line embedding vs mutation-aware conditioning across 2,920 model-condition rows, forming 1,460 paired target-drug comparisons from 28 target/model runs.
(**C**) Per-target-line mutation win rate (mutation beats free embedding).
(**D**) Mutation win fraction stratified by true effect size (|logFC|); gains concentrate on strong-effect conditions.

## Key results
- Mutation-aware conditioning wins **58.2%** of paired conditions (median Δ R²_logFC = 0.1498).
- Per-line OOD training: 10/14 lines positive median logFC R² when the target line is observed.
- Strongest line case studies: **A549** (per-line OOD) and **SHP-77** (few-shot mutation gain).

## Provenance
`madrix/figures/sec2_tahoe_genotype.py`; `madrix/results/tahoe15_fewshot_cv.csv`, `perline_ood_drug.csv`. Single-source transfer matrix: supplementary `sec2_supp_transfer_matrix`.
""",
    "sec3a_maynard_cohort": """# Figure 4 — Maynard tumor scRNA-seq cohort

**Files:** `sec3a_maynard_cohort.pdf` / `.png` / `.tiff`
**Section:** §3a Tissue cohort · **Order:** Figure 4 of 6
**Dataset:** Maynard 2020 lung tumor scRNA-seq (V2 annotation)

## Caption
**Patient lung-tumor scRNA-seq cohort for tissue application.**
(**A**) Cell-type and compartment annotation (malignant vs non-malignant).
(**B**) Malignant cells colored by patient ID (7 evaluable tumors).
(**C**) Malignant transcriptional states (MP clusters).
(**D**) Canonical cell-type marker dotplot.
(**E**) Malignant program-score violins (EMT, Alveolar, IFN/MHC, Cell cycle) by state.
(**F**) Treatment status among malignant cells (TN / TX / unknown).

## Provenance
`madrix/figures/sec3a_maynard_cohort.py`; `maynard_v2_annotation_qc.json`, `maynard_scrna_story_markers.csv`.
""",
    "sec3b_maynard_lopo": """# Figure 5 — patient LOPO tissue validation

**Files:** `sec3b_maynard_lopo.pdf` / `.png` / `.tiff`
**Section:** §3b Tissue LOPO · **Order:** Figure 5 of 6
**Dataset:** Maynard 2020 · **Validation:** leave-one-patient-out (7 folds)

## Caption
**Leave-one-patient-out validation of predicted drug responses in tumor tissue.**
(**A**) Per-patient pooled driver/state/class validation: median Pearson ΔX **0.3732** (LOPO) vs **0.1597** (pooled training).
(**B**) EMT program pred–obs scatter across driver-matched drugs; Pearson **r = 0.8247**.
(**C**) State-stratified Pearson heatmap for TH248, TH231, TH226 (EGFR/ALK patients); TH248 Respiration reaches best Pearson **0.5342**.
(**D**) TH226 strict osimertinib case: Pearson ΔX **0.4155**, shared top-20 downregulated genes.

## Limitations
TH226 captures epithelial shutdown but not the observed squamous keratin shift (KRT14/17). TH238 has no on-treatment validation.

## Provenance
`madrix/figures/sec3b_maynard_lopo.py`; `tissue_maynard_lopo/lopo_state_validation.csv`, `lopo_biological_gene_programs.csv`.
""",
    "sec3c_maynard_driver": """# Figure 6 — biological interpretation in tumor tissue

**Files:** `sec3c_maynard_driver.pdf` / `.png` / `.tiff`
**Section:** §3c Tissue driver · **Order:** Figure 6 of 6
**Dataset:** Maynard 2020 V2 pipeline (pooled training)

## Caption
**Driver-matched drug response predictions in malignant cell states.**
(**A**) Treatment-naïve malignant cell support by driver × transcriptional state.
(**B**) Driver-matched vs off-target kinase response scores (median within-state rank 14–19 of 27 drugs).
(**C**) Predicted gene-program heatmap by driver and drug class.
(**D**) Observed on-treatment alignment: strict patient/drug pairs vs pooled class-proxy validation.

## Key biology
EGFR-TKI predictions involve loss of alveolar/secretory programs (AGR2, SERPINA1, SLC34A2) and gain of IFN/stress genes. ALK validation uses class-matched TKIs (crizotinib/entrectinib) because alectinib/lorlatinib are outside the training vocabulary.

## Provenance
`madrix/figures/sec3c_maynard_driver.py`; `tissue_maynard_v2/celltype_driver_*.csv`.
""",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build main figure caption markdown files.")
    p.add_argument("--main-dir", type=pathlib.Path, default=DEFAULT_MAIN_DIR)
    p.add_argument("--cell-dir", type=pathlib.Path, default=None, help="Deprecated alias for --main-dir")
    p.add_argument("--stem", action="append", default=[], help="Only write these stems (default: all known + existing pdfs)")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    main_dir = (args.cell_dir or args.main_dir).resolve()
    main_dir.mkdir(parents=True, exist_ok=True)

    if args.stem:
        stems = args.stem
    else:
        pdf_stems = {p.stem for p in main_dir.glob("*.pdf")}
        stems = list(DEFAULT_STEMS)
        stems.extend(sorted(pdf_stems - set(DEFAULT_STEMS)))

    written = []
    for stem in stems:
        text = CAPTIONS.get(stem)
        if text is None:
            text = f"# {stem}\n\nNo registered caption for this figure stem. Add an entry to `build_cell_figure_captions.py` before using this export in a manuscript bundle.\n"
        path = main_dir / f"{stem}_caption.md"
        path.write_text(text.strip() + "\n", encoding="utf-8")
        written.append(path)

    manifest = {
        "main_dir": str(main_dir.relative_to(ROOT)),
        "captions": [p.name for p in written],
    }
    manifest_path = main_dir / "MAIN_CAPTIONS_MANIFEST.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {len(written)} captions to {main_dir}")
    print(f"wrote {manifest_path}")


if __name__ == "__main__":
    main()
