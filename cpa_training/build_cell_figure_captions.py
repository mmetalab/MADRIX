#!/usr/bin/env python3
"""Emit Cell-style caption markdown files for each cell/ figure export."""

from __future__ import annotations

import argparse
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_CELL_DIR = ROOT / "cpa_training" / "results" / "figures" / "cell"

CAPTIONS: dict[str, str] = {
    "fig1_architecture": """# Figure 1 — mutation-aware chemCPA overview

**Files:** `fig1_architecture.pdf` / `.png` / `.tiff`
**Order:** Figure 1 of 5 (Cell manuscript map)
**Model:** chemCPA (NB decoder) + MoLFormer drug embeddings + MutationEmbedding

## Caption
**Mutation-aware compositional perturbation autoencoder for lung cancer drug response.**
(**A**) Three training data axes: sci-Plex 3 A549 chemical perturbation (243k cells, 4,586 genes), Tahoe lung cell-line compendium (15 lines, ~41k cells), and Maynard 2020 patient tumor scRNA-seq (19,777 cells, 633 treatment-naïve malignant controls across 7 patients).
(**B**) Model architecture: basal count encoder → latent *z*; MoLFormer SMILES+dose conditioning; mutation/context embedding on genotype and malignant state; negative-binomial decoder predicting perturbed counts and ΔX = log1p(pred) − log1p(basal).
(**C**) Evaluation regimes mapped to main figures: unseen-drug generalization on sci-Plex (Fig 2), per-line OOD and few-shot cross-line CV on Tahoe-15 (Fig 3), and patient leave-one-patient-out tissue validation (Fig 4–5).

## Provenance
`cpa_training/plot_fig1_architecture.py`. QC counts from `maynard_v2_annotation_qc.json`, `sciplex3_tahoe5000_qc.json`.
""",
    "sciplex_cell_figure": """# Figure 2 — sci-Plex 3 A549 unseen-drug generalization

**Files:** `sciplex_cell_figure.pdf` / `.png` / `.tiff`
**Order:** Figure 2 of 5
**Dataset:** sci-Plex 3, A549 only · **Model:** chemCPA + MoLFormer 768-d embeddings

## Caption
**Reconstruction and out-of-distribution generalization of chemCPA on sci-Plex 3 A549.**
Per (drug, dose) condition, R² on top-20 differentially expressed genes in log1p space.
(**A**) Median log-fold-change R² by split (train / valid / OOD held-out drugs). OOD median ≈ **+0.56**.
(**B**) Median mean-expression R² by split (benchmark-level reconstruction).
(**C**) OOD exemplars: Givinostat (HDAC inhibitor, logFC R² ≈ **0.86**) vs Trametinib (MEK inhibitor, logFC R² ≈ **−0.28**).
(**D**) In-silico OOD effect-magnitude screen: Pearson **r = 0.97** between true and predicted mean |logFC| across 12 held-out drugs (`sciplex_ood_screen.csv`).

## Provenance
`cpa_training/plot_sciplex_cell_figure.py`; metrics from `cpa_training/results/metrics.csv`; case-study numbers from `fig_cs2_givinostat_hdac`, `fig_cs3_trametinib_kras`, `fig_cs4_counterfactual` captions.
""",
    "tahoe15_cv_figure": """# Figure 3 — Tahoe-15 cross-line mutation-aware transfer

**Files:** `tahoe15_cv_figure.pdf` / `.png` / `.tiff`
**Order:** Figure 3 of 5
**Dataset:** Tahoe lung, 15 lines (14 evaluable targets) · **Model:** mutation-aware chemCPA

## Caption
**Genotype-conditioned cross-line transfer on Tahoe lung cell lines.**
(**A**) Single-source transfer matrix (14×14): off-diagonal logFC R² near zero — drug effects do not transfer by genotype similarity alone.
(**B**) Few-shot cross-validation: free line embedding vs mutation-aware conditioning across 2,920 target–drug pairs (28 model pairs).
(**C**) Per-target-line mutation win rate (mutation beats free embedding).
(**D**) Mutation win fraction stratified by true effect size (|logFC|); gains concentrate on strong-effect conditions.

## Key results
- Mutation-aware conditioning wins **58.2%** of paired conditions (median Δ R²_logFC = 0.15).
- Per-line OOD training: 10/14 lines positive median logFC R² when the target line is observed.

## Provenance
`cpa_training/plot_tahoe15_cv_figures.py`; `cpa_training/results/tahoe15_fewshot_cv.csv`, `transfer_matrix.csv`, `perline_ood_drug.csv`.
""",
    "maynard_scrna_story": """# Figure 4 (panel A) — Maynard tumor scRNA-seq cohort

**Files:** `maynard_scrna_story.pdf` / `.png` / `.tiff`
**Order:** Figure 4 of 5 (cohort overview panel)
**Dataset:** Maynard 2020 lung tumor scRNA-seq (V2 annotation)

## Caption
**Patient lung-tumor scRNA-seq cohort for tissue application.**
(**A**) Cell-type and compartment annotation (malignant vs non-malignant).
(**B**) Driver genotype distribution across 7 patients (EGFR, ALK, KRAS, etc.).
(**C**) Malignant transcriptional states (MP clusters) and treatment-naïve malignant support.
(**D**) Gene-program markers distinguishing adenocarcinoma vs squamous-like states.

## Provenance
`cpa_training/plot_maynard_scrna_story_figure.py`; `maynard_v2_annotation_qc.json`, `maynard_scrna_story_markers.csv`.
""",
    "maynard_lopo_tissue_validation": """# Figure 4 — patient LOPO tissue validation

**Files:** `maynard_lopo_tissue_validation.pdf` / `.png` / `.tiff`
**Order:** Figure 4 of 5
**Dataset:** Maynard 2020 · **Validation:** leave-one-patient-out (7 folds)

## Caption
**Leave-one-patient-out validation of predicted drug responses in tumor tissue.**
(**A**) Per-patient pooled driver/state/class validation: median Pearson ΔX **0.37** (LOPO) vs **0.16** (pooled training).
(**B**) State-stratified Pearson heatmap for TH248, TH231, TH226 (EGFR/ALK patients).
(**C**) Gene-program concordance across driver-matched drugs; EMT/TGFβ program pred–obs **r ≈ 0.83**.
(**D**) TH226 strict osimertinib case: Pearson ΔX **0.42**, 10/10 concordant downregulated genes.

## Limitations
TH226 captures epithelial shutdown but not the observed squamous keratin shift (KRT14/17). TH238 has no on-treatment validation.

## Provenance
`cpa_training/plot_maynard_lopo_cell_figures.py`; `tissue_maynard_lopo/lopo_state_validation.csv`, `lopo_biological_gene_programs.csv`.
""",
    "maynard_tissue_application": """# Supplementary — Maynard tissue application (V1 pooled)

**Files:** `maynard_tissue_application.pdf` / `.png` / `.tiff`
**Role:** Legacy V1 pooled tissue figure (not a main manuscript figure)

## Caption
**Pooled training tissue application on Maynard 2020 (V1 pipeline).**
State-stratified drug response rankings and predicted ΔX for malignant compartments. Superseded for generalization claims by LOPO validation (`maynard_lopo_tissue_validation`).

## Provenance
`cpa_training/plot_maynard_tissue_figures.py`; `results/tissue_maynard/`.
""",
    "maynard_tissue_v2_celltype_driver": """# Figure 5 — biological interpretation in tumor tissue

**Files:** `maynard_tissue_v2_celltype_driver.pdf` / `.png` / `.tiff`
**Order:** Figure 5 of 5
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
`cpa_training/plot_maynard_tissue_v2_figures.py`; `tissue_maynard_v2/celltype_driver_*.csv`.
""",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build Cell figure caption markdown files.")
    p.add_argument("--cell-dir", type=pathlib.Path, default=DEFAULT_CELL_DIR)
    p.add_argument("--stem", action="append", default=[], help="Only write these stems (default: all known + existing pdfs)")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    args.cell_dir.mkdir(parents=True, exist_ok=True)

    if args.stem:
        stems = args.stem
    else:
        pdf_stems = {p.stem for p in args.cell_dir.glob("*.pdf")}
        stems = sorted(set(CAPTIONS) | pdf_stems)

    written = []
    for stem in stems:
        text = CAPTIONS.get(stem)
        if text is None:
            text = f"# {stem}\n\nCaption pending — add entry to `build_cell_figure_captions.py`.\n"
        path = args.cell_dir / f"{stem}_caption.md"
        path.write_text(text.strip() + "\n", encoding="utf-8")
        written.append(path)

    manifest = {
        "cell_dir": str(args.cell_dir.relative_to(ROOT)),
        "captions": [p.name for p in written],
    }
    manifest_path = args.cell_dir / "CELL_CAPTIONS_MANIFEST.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {len(written)} captions to {args.cell_dir}")
    print(f"wrote {manifest_path}")


if __name__ == "__main__":
    main()
