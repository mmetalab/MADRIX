#!/usr/bin/env python3
"""Verify the current IMPACT result snapshot against canonical files."""

from __future__ import annotations

import argparse
import json
import pathlib
import re
import sys

sys.dont_write_bytecode = True

import h5py
import numpy as np
import pandas as pd

from figure_registry import MAIN_DIR, MAIN_STEMS, SUPP_DIR, SUPPLEMENTARY_STEMS

ROOT = pathlib.Path(__file__).resolve().parents[1]
MADRIX_DIR = ROOT / "madrix"
RESULTS = MADRIX_DIR / "results"
PANELS_DIR = MADRIX_DIR / "results" / "figures" / "panels"
EXPLORATION_DIR = ROOT / "datasets" / "exploration"
MARKDOWN_ROOTS = [
    MADRIX_DIR,
    ROOT / "docs" / "tutorials",
    EXPLORATION_DIR,
]
GENERATED_CACHE_ROOTS = [
    MADRIX_DIR,
    ROOT / "docs",
    EXPLORATION_DIR,
]

EXPLORATION_STEMS = [
    "fig_E1_mutation_oncoprint",
    "fig_E2_sciplex_moa",
    "fig_E2_tahoe_moa",
    "fig_E3_joint_response_mutation_umap",
    "fig_E3_tahoe_mutation_context_umap",
]

EXPECTED_DATASET_SUMMARY = {
    "sci-Plex 3 (A549)": {
        "cells": 243_373,
        "genes": 5_000,
        "cell_lines": 1,
        "drugs": 188,
        "doses": 5,
        "controls": 5_857,
        "dose_values": "0,10,100,1000,10000 nM",
    },
    "Tahoe-100M (lung)": {
        "cells": 40_707,
        "genes": 5_000,
        "cell_lines": 15,
        "drugs": 379,
        "doses": 6,
        "controls": 516,
        "dose_values": "0,0.05,0.275,0.5,2.525,5 uM",
    },
}

EXPECTED_SHAPES = {
    ROOT / "datasets" / "sciplex3_a549_cpa.h5ad": (243_373, 5_000),
    ROOT / "datasets" / "tahoe_lung_full.h5ad": (40_707, 5_000),
    ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready_v2.h5ad": (19_777, 5_000),
}

LUNG_DRIVER_GENES = [
    "KRAS",
    "EGFR",
    "TP53",
    "STK11",
    "KEAP1",
    "NF1",
    "BRAF",
    "MET",
    "ALK",
    "ROS1",
    "RET",
    "ERBB2",
    "PIK3CA",
    "PTEN",
    "RB1",
    "CDKN2A",
    "CDKN2B",
    "SMARCA4",
    "ARID1A",
    "NOTCH1",
    "FAT1",
    "NFE2L2",
    "MYC",
    "MDM2",
    "CCND1",
    "FGFR1",
    "FGFR3",
    "SOX2",
    "TERT",
    "ATM",
]

TAHOE_ALL_LINES = [
    "A549",
    "A-427",
    "HOP62",
    "NCI-H23",
    "NCI-H460",
    "NCI-H596",
    "NCI-H661",
    "NCI-H1573",
    "NCI-H1792",
    "NCI-H2030",
    "NCI-H2122",
    "NCI-H2347",
    "SHP-77",
    "SW 900",
    "SW 1271",
]

TAHOE_EVALUABLE_LINES = [
    "A-427",
    "A549",
    "HOP62",
    "NCI-H1573",
    "NCI-H1792",
    "NCI-H2030",
    "NCI-H2122",
    "NCI-H23",
    "NCI-H2347",
    "NCI-H596",
    "NCI-H661",
    "SHP-77",
    "SW 1271",
    "SW 900",
]

H5AD_SCHEMA_EXPECTATIONS = {
    ROOT / "datasets" / "sciplex3_a549_cpa.h5ad": {
        "obs": [
            "canonical_smiles",
            "cell_line",
            "control",
            "dose_value",
            "drug",
            "log_dose",
            "pathway_level_1",
            "pathway_level_2",
            "split",
            "target",
            "time",
        ],
        "var": ["ensembl_id", "gene_symbol", "n_cells"],
    },
    ROOT / "datasets" / "tahoe_lung_full.h5ad": {
        "obs": ["canonical_smiles", "cell_line_id", "cell_name", "dose_value", "drug", "log_dose", "moa-fine"],
        "var": ["ensembl_id", "gene_symbol", "n_cells", "token_id"],
        "obsm": ["mutation_features"],
        "uns": ["mutation_feature_names", "tahoe_dose_patch"],
    },
    ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready_v2.h5ad": {
        "obs": [
            "active_driver_genes",
            "cell_state_clean",
            "cell_type_clean",
            "driver_variant",
            "genetic_hormonal_features",
            "is_malignant",
            "patient_id",
            "prediction_support",
            "primary_driver_gene",
            "tn_group_n",
            "treated_naive",
            "treatment_state",
        ],
        "var": ["ensembl_id", "gene_symbol", "n_cells", "token_id"],
        "obsm": ["mutation_features", "mutation_features_v2"],
        "uns": ["gene_coverage", "matched_genes", "mutation_feature_names", "mutation_feature_names_v2"],
    },
}

EXPIRED_ARTIFACT_PATHS = [
    ROOT / "datasets" / "expr_features",
    MADRIX_DIR / ".DS_Store",
    RESULTS / ".DS_Store",
    RESULTS / "molformer_tissue_maynard_v2_smoke_cache.npz",
    RESULTS / "tahoe15_fewshot_cv_rich_smoke.csv",
    RESULTS / "tissue_maynard_smoke",
    RESULTS / "tissue_maynard_smoke_dosefix",
    RESULTS / "tissue_maynard_smoke_eval",
    RESULTS / "tissue_maynard_v2_smoke",
    RESULTS / "tissue_maynard",
    RESULTS / "phase2_fewshot.csv",
    RESULTS / "phase2b_a549.csv",
    RESULTS / "figures" / "legacy",
    RESULTS / "figures" / "cell",
    RESULTS / "figures" / "dev",
    RESULTS / "figures" / "dev" / "maynard_tissue_application.png",
    RESULTS / "figures" / "dev" / "maynard_tissue_application.tiff",
    RESULTS / "figures" / "dev" / "maynard_tissue_application_caption.md",
    RESULTS / "figures" / "dev" / "maynard_tissue_v2_celltype_driver_smoke.pdf",
    RESULTS / "figures" / "dev" / "maynard_tissue_v2_celltype_driver_smoke.png",
    RESULTS / "figures" / "dev" / "maynard_tissue_v2_celltype_driver_smoke.tiff",
    RESULTS / "figures" / "dev" / "maynard_tissue_v2_celltype_driver_smoke_caption.md",
    EXPLORATION_DIR / "fig_E2_drug_characterization.pdf",
    EXPLORATION_DIR / "fig_E2_drug_characterization.png",
    EXPLORATION_DIR / "fig_E2_drug_characterization.tiff",
    EXPLORATION_DIR / "fig_E2_drug_characterization_caption.md",
    EXPLORATION_DIR / "fig_E3_expression_umap.pdf",
    EXPLORATION_DIR / "fig_E3_expression_umap.png",
    EXPLORATION_DIR / "fig_E3_expression_umap.tiff",
    EXPLORATION_DIR / "fig_E3_expression_umap_caption.md",
    EXPLORATION_DIR / "panels",
]

TEXT_CLAIM_EXPECTATIONS = {
    MADRIX_DIR / "PROJECT_REPORT.md": [
        "0.5599",
        "0.9668",
        "0.9630",
        "0.9333",
        "0.8617",
        "58.2%",
        "1,460",
        "2,920",
        "0.3732",
        "0.1597",
        "0.4155",
        "0.8247",
        "0.5342",
        "Six-figure map",
    ],
    MADRIX_DIR / "MANUSCRIPT_RESULTS_DRAFT.md": [
        "40,707",
        "0.5599",
        "−0.4007",
        "−0.5222",
        "0.9785",
        "0.9887",
        "0.9855",
        "0.9630",
        "0.9333",
        "0.8617",
        "0.9668",
        "-5.4224",
        "58.2%",
        "1,460",
        "0.1498",
        "0.674",
        "0.3732",
        "0.1597",
        "0.4155",
        "0.8247",
        "0.5342",
    ],
    MADRIX_DIR / "RESULTS_SECTIONS_CELL.md": [
        "0.5599",
        "0.9630",
        "0.9333",
        "0.8617",
        "0.9668",
        "0.674",
        "58.2%",
        "1,460",
        "0.1498",
        "0.3732",
        "0.1597",
        "0.4155",
        "0.8247",
        "0.5342",
    ],
    MADRIX_DIR / "CURRENT_PROJECT_FRAME.md": [
        "0.5599",
        "58.2%",
        "1,460",
        "2,920",
        "0.3732",
        "0.1597",
        "0.8247",
        "0.4155",
    ],
    MADRIX_DIR / "PROJECT_AUDIT.md": [
        "40,707 cells",
        "58.2%",
        "1,460",
        "2,920",
        "0.3732",
        "0.1597",
        "0.8247",
        "0.4155",
    ],
    MADRIX_DIR / "PAPER_FIGURES_PLAN.md": [
        "r=0.9668",
        "Status note (2026-07-07)",
    ],
    MADRIX_DIR / "build_data_exploration_figures.py": [
        "E3 joint",
    ],
    MADRIX_DIR / "plot_E1_mutation_status.py": [
        "pathway-membership penalty",
        "colored by shared pathway",
    ],
    MADRIX_DIR / "plot_E2_drug_functions.py": [
        "annotated MOA bar plots",
    ],
    MADRIX_DIR / "plot_E3_expression_cells.py": [
        "Primary build writes one Cell-style figure",
        "mutation context",
    ],
    MADRIX_DIR / "FIFTEEN_LINE_MUTATION_AWARE_PLAN.md": [
        "0.9222",
        "-5.4224",
        "58.2%",
        "1,460",
        "2,920",
        "0.1498",
    ],
    MADRIX_DIR / "plot_fig1_architecture.py": [
        "40,707",
        "§3a–c",
    ],
    MADRIX_DIR / "plot_sciplex_cell_figure.py": [
        "r = {r:.4f}",
    ],
    MADRIX_DIR / "plot_supplementary_figures.py": [
        "r = {r:.4f}",
    ],
    ROOT / "docs" / "tutorials" / "modeling_story_sciplex_tahoe.md": [
        "40,707",
        "0.5599",
        "0.9630",
        "0.9333",
        "0.8617",
        "0.9668",
        "-5.4224",
        "58.2%",
        "1,460",
        "2,920",
        "0.1498",
        "0.674",
        "sec1_sciplex_chemistry",
        "SUPPLEMENTARY_FIGURES_CELL.md",
    ],
    ROOT / "docs" / "tutorials" / "lung_cancer_mutation_aware.md": [
        "0.3732",
        "0.1597",
        "0.4155",
    ],
    MADRIX_DIR / "TAHOE_15LINE_CV_REPORT.md": [
        "Rows: 2,920.",
        "Paired target-drug conditions: 1,460.",
        "Median delta R2 logFC (mutation - free): 0.150.",
        "Fraction of paired conditions where mutation > free: 0.582.",
        "| A549 | 94 | -2.653 | -0.654 | 1.999 |",
    ],
    MADRIX_DIR / "TAHOE_15LINE_PERFORMANCE_REPORT.md": [
        "40,707 cells x 5,000 HVG.",
        "10/14 evaluable lines have positive median logFC R2.",
        "Diagonal/self R2 mean median: 0.9222.",
        "Off-diagonal R2 mean median: 0.2360.",
        "Off-diagonal R2 logFC median: -5.4224.",
        "Mutation win fraction: 58.2%.",
        "Median delta R2 logFC (mutation - free): +0.1498.",
    ],
    MADRIX_DIR / "TAHOE_RESULTS_PACK.md": [
        "58.2% of 1,460 paired target-drug comparisons",
        "2,920 model-condition rows",
        "canonical headline",
        "82% nearest-true-neighbor line recovery",
    ],
    RESULTS / "tissue_maynard_lopo" / "MAYNARD_LOPO_CV_REPORT.md": [
        "Folds completed: 7.",
        "| pooled_driver_state_class | 92 | 0.373 | 0.373 | 0.270 | 76 | 0.373 |",
        "| strict_patient_state_drug | 1 | 0.416 | 0.416 | 0.210 | 1 | 0.416 |",
        "pooled_driver_state_class: n=92, median Pearson=0.160",
    ],
    RESULTS / "tissue_maynard_lopo" / "MAYNARD_LOPO_STATE_VALIDATION.md": [
        "Rows: 93 (matched driver drugs: 77).",
        "| Respiration | 0.533 |",
        "no evaluable TX cells",
    ],
    RESULTS / "tissue_maynard_lopo" / "MAYNARD_LOPO_BIOLOGICAL_INSIGHTS.md": [
        "| EMT | 77 | 0.825 |",
        "Pearson",
        "0.416",
        "0.534",
    ],
    RESULTS / "tissue_maynard_v2" / "TISSUE_MAYNARD_V2_VALIDATION_REPORT.md": [
        "Driver-matched prediction rows: 218",
        "| Scope | Rows | Median Pearson | Median cosine | Median top100-up | Median top100-down | Median TX cells |",
        "| pooled_driver_state_class | 92 | 0.160 | 0.160 | 0.180 | 0.350 | 75.000 |",
        "| strict_patient_state_drug | 1 | 0.197 | 0.196 | 0.210 | 0.550 | 13.000 |",
    ],
    RESULTS / "tissue_maynard_v2" / "MAYNARD_SCRNA_STORY_FIGURE_REPORT.md": [
        "results/figures/main/sec3a_maynard_cohort.pdf",
        "## Cohort characterization",
        "Marker genes plotted:",
        "Treatment-state counts in malignant panel:",
    ],
    RESULTS / "tissue_maynard_v2" / "maynard_scrna_story_markers.csv": [
        "plotted,,,EPCAM",
        "cell_type_deg,Macrophage,1,TYROBP",
        "malignant_state_deg,Malignant,1,EEF2",
    ],
    RESULTS / "figures" / "README.md": [
        "0.5599",
        "0.9630",
        "0.9333",
        "0.8617",
        "0.9668",
        "0.674",
        "0.1498",
        "0.3732",
        "0.8247",
    ],
    RESULTS / "figures" / "RESULTS_INDEX.md": [
        "0.5599",
        "0.674",
        "58.2%",
        "0.3732",
        "0.8247",
    ],
    RESULTS / "figures" / "main" / "sec2_tahoe_genotype_caption.md": [
        "10/14",
        "0.674",
        "2,920",
        "1,460",
        "58.2%",
        "0.1498",
    ],
    RESULTS / "figures" / "main" / "sec0_architecture_caption.md": [
        "243,373",
        "5,000 HVGs",
        "40,707",
        "19,777",
        "§3a–c",
    ],
    RESULTS / "figures" / "main" / "sec1_sciplex_chemistry_caption.md": [
        "0.5599",
        "0.9630",
        "0.9333",
        "0.8617",
        "0.9668",
    ],
    RESULTS / "figures" / "main" / "sec3b_maynard_lopo_caption.md": [
        "0.3732",
        "0.1597",
        "0.5342",
        "0.8247",
        "0.4155",
    ],
}

EXPECTED_ASSET_KEY_CSVS = [
    "results/metrics.csv",
    "results/tahoe15_fewshot_cv.csv",
    "results/tissue_maynard_lopo/lopo_cv_summary.csv",
    "results/tissue_maynard_lopo/lopo_state_validation.csv",
    "results/tissue_maynard_lopo/lopo_biological_gene_programs.csv",
]

EXPECTED_ASSET_TEXT = [
    "MANUSCRIPT_RESULTS_DRAFT.md",
    "RESULTS_SECTIONS_CELL.md",
    "SUPPLEMENTARY_FIGURES_CELL.md",
]

EXPECTED_PROJECT_REPORT_KEY_FILES = [
    "results/metrics.csv",
    "results/sciplex_ood_screen.csv",
    "results/tahoe15_fewshot_cv.csv",
    "results/transfer_matrix.csv",
    "results/perline_ood_drug.csv",
    "results/tissue_maynard_lopo/lopo_cv_summary.csv",
    "results/tissue_maynard_lopo/lopo_state_validation.csv",
    "results/tissue_maynard_lopo/lopo_biological_gene_programs.csv",
]

STALE_REFERENCE_TERMS = [
    "tahoe_lung_subset_sub",
    "datasets/expr_features",
    "expr_features/",
    "fig_E2_drug_characterization",
    "fig_E3_expression_umap",
    "tissue_maynard_smoke",
    "tissue_maynard_v2_smoke",
    "maynard_tissue_v2_celltype_driver_smoke",
    "results/figures/cell/",
    "figures/cell/",
    "results/figures/legacy/",
    "figures/legacy/",
    "`fig1_architecture`",
    "`sciplex_cell_figure`",
    "`tahoe15_cv_figure`",
    "`maynard_scrna_story`",
    "`maynard_lopo_tissue_validation`",
    "`maynard_tissue_v2_celltype_driver`",
    "`fig_cs3_trametinib_kras`",
    "fig1_architecture.pdf",
    "fig1_architecture.png",
    "sciplex_cell_figure.pdf",
    "tahoe15_cv_figure.pdf",
]

STALE_REFERENCE_CONTEXT_MARKERS = [
    "Legacy note",
    "Status note",
    "Project audit",
    "Results verification snapshot",
    "scope-locked",
    "Historical",
]

MIN_EXPORT_BYTES = 1_000
MIN_CAPTION_BYTES = 80


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Verify the current IMPACT result snapshot.")
    p.add_argument("--main-dir", type=pathlib.Path, default=MAIN_DIR)
    p.add_argument("--cell-dir", type=pathlib.Path, default=None, help="Deprecated alias for --main-dir")
    p.add_argument("--supp-dir", type=pathlib.Path, default=SUPP_DIR)
    p.add_argument("--exploration-dir", type=pathlib.Path, default=EXPLORATION_DIR)
    return p.parse_args()


class Verifier:
    def __init__(self) -> None:
        self.failures: list[str] = []

    def ok(self, label: str, detail: str = "") -> None:
        print(f"OK   {label}{': ' + detail if detail else ''}")

    def fail(self, label: str, detail: str) -> None:
        msg = f"{label}: {detail}"
        self.failures.append(msg)
        print(f"FAIL {msg}")

    def expect(self, label: str, actual, expected) -> None:
        if actual == expected:
            self.ok(label, str(actual))
        else:
            self.fail(label, f"expected {expected!r}, observed {actual!r}")

    def approx(self, label: str, actual: float, expected: float, tol: float = 1e-6) -> None:
        if abs(actual - expected) <= tol:
            self.ok(label, f"{actual:.6f}")
        else:
            self.fail(label, f"expected {expected:.6f}, observed {actual:.6f}")

    def exists(self, path: pathlib.Path) -> bool:
        if path.exists():
            return True
        self.fail("missing file", rel(path))
        return False


def rel(path: pathlib.Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def h5ad_shape(path: pathlib.Path) -> tuple[int, int]:
    with h5py.File(path, "r") as h5:
        shape = tuple(int(x) for x in h5["X"].attrs["shape"])
    return shape


def decode_h5_string(value) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def h5_categories(h5: h5py.File, key: str) -> list[str]:
    return [decode_h5_string(x) for x in h5["obs"][key]["categories"][:]]


def h5_uns_strings(h5: h5py.File, key: str) -> list[str]:
    return [decode_h5_string(x) for x in h5["uns"][key][:]]


def check_h5_group_keys(v: Verifier, h5: h5py.File, path: pathlib.Path, group: str, required: list[str]) -> bool:
    if group not in h5:
        v.fail(f"h5ad missing {group} group", rel(path))
        return False
    missing = sorted(set(required) - set(h5[group].keys()))
    if missing:
        v.fail(f"h5ad {group} schema {rel(path)}", "missing " + ", ".join(missing))
        return False
    v.ok(f"h5ad {group} schema {rel(path)}", f"{len(required)} required keys")
    return True


def read_csv_required(v: Verifier, path: pathlib.Path) -> pd.DataFrame | None:
    if not v.exists(path):
        return None
    try:
        return pd.read_csv(path)
    except Exception as exc:  # pragma: no cover - surfaced in CLI output
        v.fail("unreadable CSV", f"{rel(path)}: {exc}")
        return None


def check_csv_table(v: Verifier, path: pathlib.Path, required_columns: list[str], expected_rows: int) -> pd.DataFrame | None:
    df = read_csv_required(v, path)
    if df is None:
        return None
    v.expect(f"CSV rows {rel(path)}", len(df), expected_rows)
    missing = sorted(set(required_columns) - set(df.columns))
    if missing:
        v.fail(f"CSV columns {rel(path)}", "missing " + ", ".join(missing))
    else:
        v.ok(f"CSV columns {rel(path)}", f"{len(required_columns)} required columns")
    return df


def check_export_file(v: Verifier, path: pathlib.Path, ext: str) -> bool:
    if not v.exists(path):
        return False
    size = path.stat().st_size
    if size < MIN_EXPORT_BYTES:
        v.fail("small figure export", f"{rel(path)} has {size} bytes")
        return False
    header = path.read_bytes()[:8]
    if ext == "pdf" and not header.startswith(b"%PDF"):
        v.fail("invalid PDF export", rel(path))
        return False
    if ext == "png" and header != b"\x89PNG\r\n\x1a\n":
        v.fail("invalid PNG export", rel(path))
        return False
    if ext == "tiff" and header[:4] not in {b"II*\x00", b"MM\x00*"}:
        v.fail("invalid TIFF export", rel(path))
        return False
    return True


def check_caption_file(v: Verifier, path: pathlib.Path) -> bool:
    if not v.exists(path):
        return False
    size = path.stat().st_size
    if size < MIN_CAPTION_BYTES:
        v.fail("small figure caption", f"{rel(path)} has {size} bytes")
        return False
    return True


def check_h5ads(v: Verifier) -> None:
    for path, expected_shape in EXPECTED_SHAPES.items():
        if not v.exists(path):
            continue
        v.expect(f"h5ad shape {rel(path)}", h5ad_shape(path), expected_shape)

        with h5py.File(path, "r") as h5:
            schema_ok = True
            for group, required in H5AD_SCHEMA_EXPECTATIONS[path].items():
                schema_ok &= check_h5_group_keys(v, h5, path, group, required)
            if not schema_ok:
                continue
            v.expect(f"h5ad var genes {rel(path)}", int(h5["var"]["gene_symbol"].shape[0]), expected_shape[1])

            if path.name == "sciplex3_a549_cpa.h5ad":
                dose = np.asarray(h5["obs"]["dose_value"], dtype=float)
                time = np.asarray(h5["obs"]["time"], dtype=float)
                controls = np.asarray(h5["obs"]["control"], dtype=int)
                v.expect("sci-Plex cell-line categories", h5_categories(h5, "cell_line"), ["A549"])
                v.expect("sci-Plex drug categories", len(h5_categories(h5, "drug")), 188)
                v.expect("sci-Plex dose values", [float(x) for x in sorted(np.unique(dose))], [0.0, 10.0, 100.0, 1000.0, 10000.0])
                v.expect("sci-Plex time values", [float(x) for x in sorted(np.unique(time))], [24.0, 72.0])
                v.expect("sci-Plex controls", int(controls.sum()), 5857)
                v.expect("sci-Plex pathway-level-1 categories", len(h5_categories(h5, "pathway_level_1")), 17)
                v.expect("sci-Plex target categories", len(h5_categories(h5, "target")), 86)

            elif path.name == "tahoe_lung_full.h5ad":
                dose = np.asarray(h5["obs"]["dose_value"], dtype=float)
                cell_names = h5_categories(h5, "cell_name")
                v.expect("Tahoe cell-line categories", cell_names, TAHOE_ALL_LINES)
                v.expect("Tahoe drug categories", len(h5_categories(h5, "drug")), 379)
                v.expect("Tahoe dose values", [float(x) for x in sorted(np.unique(dose))], [0.0, 0.05, 0.275, 0.5, 2.525, 5.0])
                v.expect("Tahoe controls by dose", int((dose == 0).sum()), 516)
                v.approx("Tahoe nonzero-dose fraction", float((dose != 0).mean()), 0.9873240474611247)
                v.expect("Tahoe MOA fine categories", len(h5_categories(h5, "moa-fine")), 27)
                v.expect("Tahoe mutation feature matrix shape", tuple(int(x) for x in h5["obsm"]["mutation_features"].shape), (expected_shape[0], 30))
                v.expect("Tahoe mutation feature names", h5_uns_strings(h5, "mutation_feature_names"), LUNG_DRIVER_GENES)

            elif path.name == "maynard2020_cpa_ready_v2.h5ad":
                malignant = np.asarray(h5["obs"]["is_malignant"], dtype=bool)
                tn_group_n = np.asarray(h5["obs"]["tn_group_n"], dtype=int)
                v.expect("Maynard V2 patient categories", len(h5_categories(h5, "patient_id")), 28)
                v.expect("Maynard V2 primary driver categories", h5_categories(h5, "primary_driver_gene"), ["ALK", "BRAF", "EGFR", "KRAS", "ROS1", "unknown"])
                v.expect("Maynard V2 malignant state categories", len(h5_categories(h5, "cell_state_clean")), 47)
                v.expect("Maynard V2 cell-type categories", len(h5_categories(h5, "cell_type_clean")), 13)
                v.expect("Maynard V2 malignant cells", int(malignant.sum()), 3184)
                v.expect("Maynard V2 treated-naive categories", h5_categories(h5, "treated_naive"), ["naive", "treated"])
                v.expect("Maynard V2 max TN group support", int(tn_group_n.max()), 65)
                v.expect("Maynard mutation feature matrix shape", tuple(int(x) for x in h5["obsm"]["mutation_features"].shape), (expected_shape[0], 30))
                v.expect("Maynard V2 mutation feature matrix shape", tuple(int(x) for x in h5["obsm"]["mutation_features_v2"].shape), (expected_shape[0], 30))
                v.expect("Maynard mutation feature names", h5_uns_strings(h5, "mutation_feature_names"), LUNG_DRIVER_GENES)
                v.expect("Maynard V2 mutation feature names", h5_uns_strings(h5, "mutation_feature_names_v2"), LUNG_DRIVER_GENES)


def check_result_tables(v: Verifier) -> None:
    metrics = check_csv_table(
        v,
        RESULTS / "metrics.csv",
        ["drug", "dose", "split", "n_top", "n_cells", "r2_mean_deg", "r2_var_deg", "r2_mean_lfc_deg"],
        2244,
    )
    if metrics is not None:
        v.expect("metrics split values", sorted(metrics["split"].dropna().unique().tolist()), ["ood", "train", "valid"])
        v.expect("metrics n_top values", sorted(int(x) for x in metrics["n_top"].dropna().unique()), [10, 20, 50])
        v.expect("metrics dose values", sorted(float(x) for x in metrics["dose"].dropna().unique()), [10.0, 100.0, 1000.0, 10000.0])
        v.expect("metrics drug count", int(metrics["drug"].nunique()), 187)

    screen = check_csv_table(
        v,
        RESULTS / "sciplex_ood_screen.csv",
        ["drug", "short", "dose_nM", "n_cells", "true_mag", "pred_mag", "r2_lfc", "pearson_r"],
        12,
    )
    if screen is not None:
        v.expect("sci-Plex OOD screen drug count", int(screen["drug"].nunique()), 12)
        v.expect("sci-Plex OOD screen doses", sorted(float(x) for x in screen["dose_nM"].dropna().unique()), [10000.0])

    perline = check_csv_table(
        v,
        RESULTS / "perline_ood_drug.csv",
        ["line", "drug", "n_cells", "r2_mean", "r2_lfc"],
        283,
    )
    if perline is not None:
        v.expect("per-line OOD evaluable lines", sorted(perline["line"].dropna().unique().tolist()), TAHOE_EVALUABLE_LINES)
        positive = int((perline.groupby("line")["r2_lfc"].median() > 0).sum())
        v.expect("per-line positive median logFC lines", positive, 10)

    transfer = check_csv_table(
        v,
        RESULTS / "transfer_matrix.csv",
        ["src", "tgt", "n_drugs", "r2_mean", "r2_lfc"],
        196,
    )
    if transfer is not None:
        v.expect("transfer matrix source lines", sorted(transfer["src"].dropna().unique().tolist()), TAHOE_EVALUABLE_LINES)
        v.expect("transfer matrix target lines", sorted(transfer["tgt"].dropna().unique().tolist()), TAHOE_EVALUABLE_LINES)
        v.expect("transfer matrix diagonal rows", int((transfer["src"] == transfer["tgt"]).sum()), 14)
        v.expect("transfer matrix off-diagonal rows", int((transfer["src"] != transfer["tgt"]).sum()), 182)

    cv = check_csv_table(
        v,
        RESULTS / "tahoe15_fewshot_cv.csv",
        [
            "target_line",
            "drug",
            "model",
            "seed",
            "n_cells",
            "n_controls",
            "n_source_lines",
            "r2_mean",
            "r2_lfc",
            "pearson_lfc",
            "elapsed_train_min",
            "genotype_mode",
        ],
        2920,
    )
    if cv is not None:
        v.expect("Tahoe CV target lines", sorted(cv["target_line"].dropna().unique().tolist()), TAHOE_EVALUABLE_LINES)
        v.expect("Tahoe CV model arms", sorted(cv["model"].dropna().unique().tolist()), ["free", "mutation"])
        v.expect("Tahoe CV seed values", sorted(int(x) for x in cv["seed"].dropna().unique()), [0])
        v.expect("Tahoe CV drug count", int(cv["drug"].nunique()), 285)
        paired = cv.pivot_table(index=["target_line", "drug", "seed"], columns="model", values="r2_lfc").dropna(subset=["free", "mutation"])
        v.expect("Tahoe CV paired comparison rows", len(paired), 1460)

    lopo_summary = check_csv_table(
        v,
        RESULTS / "tissue_maynard_lopo" / "lopo_cv_summary.csv",
        ["holdout_patient", "n_predictions", "n_validation_rows", "n_strict_validation", "median_driver_matched_rank", "status"],
        7,
    )
    if lopo_summary is not None:
        v.expect("LOPO holdout patients", sorted(lopo_summary["holdout_patient"].dropna().unique().tolist()), ["TH205", "TH225", "TH226", "TH227", "TH231", "TH238", "TH248"])
        v.expect("LOPO fold statuses", sorted(lopo_summary["status"].dropna().unique().tolist()), ["ok"])

    lopo_state = check_csv_table(
        v,
        RESULTS / "tissue_maynard_lopo" / "lopo_state_validation.csv",
        ["holdout_patient", "patient_id", "cell_state_clean", "primary_driver_gene", "drug", "driver_matched_drug", "validation_scope", "pearson_delta", "top100_up_overlap"],
        93,
    )
    if lopo_state is not None:
        v.expect("LOPO state validation scopes", sorted(lopo_state["validation_scope"].dropna().unique().tolist()), ["pooled_driver_state_class", "strict_patient_state_drug"])
        v.expect("LOPO state validation patients", sorted(lopo_state["patient_id"].dropna().unique().tolist()), ["TH205", "TH226", "TH227", "TH231", "TH248"])

    lopo_bio = check_csv_table(
        v,
        RESULTS / "tissue_maynard_lopo" / "lopo_biological_gene_programs.csv",
        ["validation_scope", "patient_id", "cell_state_clean", "drug", "driver_matched_drug", "pearson_delta", "pred_prog_EMT", "obs_prog_EMT", "shared_down_top20"],
        93,
    )
    if lopo_bio is not None:
        v.expect("LOPO biological validation scopes", sorted(lopo_bio["validation_scope"].dropna().unique().tolist()), ["pooled_driver_state_class", "strict_patient_state_drug"])
        v.expect("LOPO biological row alignment", len(lopo_bio), len(lopo_state) if lopo_state is not None else 93)

    v2_pred = check_csv_table(
        v,
        RESULTS / "tissue_maynard_v2" / "celltype_driver_predictions.csv",
        ["prediction_id", "patient_id", "primary_driver_gene", "cell_state_clean", "drug", "driver_matched_drug", "response_score", "within_state_rank"],
        1560,
    )
    if v2_pred is not None:
        v.expect("Maynard V2 prediction patients", sorted(v2_pred["patient_id"].dropna().unique().tolist()), ["TH205", "TH225", "TH226", "TH227", "TH231", "TH238", "TH248"])
        v.expect("Maynard V2 prediction drivers", sorted(v2_pred["primary_driver_gene"].dropna().unique().tolist()), ["ALK", "BRAF", "EGFR", "KRAS"])
        v.expect("Maynard V2 predicted drug count", int(v2_pred["drug"].nunique()), 65)
        matched = v2_pred["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])
        v.expect("Maynard V2 driver-matched prediction rows", int(matched.sum()), 218)

    v2_val = check_csv_table(
        v,
        RESULTS / "tissue_maynard_v2" / "celltype_driver_observed_validation.csv",
        ["validation_scope", "prediction_id", "patient_id", "primary_driver_gene", "cell_state_clean", "drug", "driver_matched_drug", "pearson_delta", "top100_up_overlap"],
        93,
    )
    if v2_val is not None:
        v.expect("Maynard V2 validation scopes", sorted(v2_val["validation_scope"].dropna().unique().tolist()), ["pooled_driver_state_class", "strict_patient_state_drug"])
        v.expect("Maynard V2 validation patients", sorted(v2_val["patient_id"].dropna().unique().tolist()), ["TH205", "TH226", "TH227", "TH231", "TH248"])

    driver_summary = check_csv_table(
        v,
        RESULTS / "tissue_maynard_v2" / "driver_matched_rank_summary.csv",
        ["primary_driver_gene", "cell_state_clean", "n_predictions", "n_matched", "matched_mean_rank", "unmatched_mean_rank"],
        21,
    )
    if driver_summary is not None:
        v.expect("Maynard V2 driver-summary drivers", sorted(driver_summary["primary_driver_gene"].dropna().unique().tolist()), ["ALK", "BRAF", "EGFR", "KRAS"])


def compute_snapshot_metrics() -> dict[str, float | int]:
    metrics = pd.read_csv(RESULTS / "metrics.csv")
    ood20 = metrics[(metrics["split"] == "ood") & (metrics["n_top"] == 20)]
    giv = ood20[(ood20["drug"] == "Givinostat (ITF2357)") & (ood20["dose"] == 10000)]
    prac = ood20[(ood20["drug"] == "Pracinostat (SB939)") & (ood20["dose"] == 10000)]
    dac = ood20[(ood20["drug"] == "Dacinostat (LAQ824)") & (ood20["dose"] == 10000)]

    screen = pd.read_csv(RESULTS / "sciplex_ood_screen.csv")

    cv = pd.read_csv(RESULTS / "tahoe15_fewshot_cv.csv")
    paired = cv.pivot_table(index=["target_line", "drug", "seed"], columns="model", values="r2_lfc")
    paired = paired.dropna(subset=["free", "mutation"])
    delta = paired["mutation"] - paired["free"]

    lopo = pd.read_csv(RESULTS / "tissue_maynard_lopo" / "lopo_biological_gene_programs.csv")
    pooled = lopo[lopo["validation_scope"] == "pooled_driver_state_class"]
    matched = lopo[lopo["driver_matched_drug"] == True]

    pooled_v2 = pd.read_csv(RESULTS / "tissue_maynard_v2" / "celltype_driver_observed_validation.csv")
    pooled_v2 = pooled_v2[pooled_v2["validation_scope"] == "pooled_driver_state_class"]

    th226 = pd.read_csv(RESULTS / "tissue_maynard_lopo" / "fold_TH226" / "observed_validation.csv")
    strict = th226[th226["validation_scope"] == "strict_patient_state_drug"]

    state = pd.read_csv(RESULTS / "tissue_maynard_lopo" / "lopo_state_validation.csv")
    resp = state[(state["holdout_patient"] == "TH248") & (state["cell_state_clean"] == "Respiration")]
    return {
        "sci_plex_ood_logfc_median": float(ood20["r2_mean_lfc_deg"].median()),
        "givinostat_10uM_ood_logfc_r2": float(giv["r2_mean_lfc_deg"].iloc[0]),
        "pracinostat_10uM_ood_logfc_r2": float(prac["r2_mean_lfc_deg"].iloc[0]),
        "dacinostat_10uM_ood_logfc_r2": float(dac["r2_mean_lfc_deg"].iloc[0]),
        "ood_effect_magnitude_pearson_r": float(screen["true_mag"].corr(screen["pred_mag"])),
        "tahoe_model_rows": int(len(cv)),
        "tahoe_paired_comparisons": int(len(paired)),
        "tahoe_mutation_win_percent": float(100 * (delta > 0).mean()),
        "tahoe_median_delta_r2_logfc": float(delta.median()),
        "lopo_pooled_pearson_deltaX": float(pooled["pearson_delta"].median()),
        "pooled_training_pearson_deltaX": float(pooled_v2["pearson_delta"].median()),
        "lopo_strict_th226_osimertinib_pearson": float(strict["pearson_delta"].iloc[0]),
        "emt_program_pred_obs_r_driver_matched": float(matched["pred_prog_EMT"].corr(matched["obs_prog_EMT"])),
        "th248_respiration_best_pearson": float(resp["pearson_delta"].max()),
    }


def compute_manifest_claims(metrics: dict[str, float | int] | None = None) -> dict:
    metrics = metrics or compute_snapshot_metrics()
    return {
        "sci_plex_ood_logfc_median": f"{metrics['sci_plex_ood_logfc_median']:.4f}",
        "givinostat_10uM_ood_logfc_r2": f"{metrics['givinostat_10uM_ood_logfc_r2']:.4f}",
        "pracinostat_10uM_ood_logfc_r2": f"{metrics['pracinostat_10uM_ood_logfc_r2']:.4f}",
        "dacinostat_10uM_ood_logfc_r2": f"{metrics['dacinostat_10uM_ood_logfc_r2']:.4f}",
        "ood_effect_magnitude_pearson_r": f"{metrics['ood_effect_magnitude_pearson_r']:.4f}",
        "tahoe_mutation_win_rate": f"{metrics['tahoe_mutation_win_percent']:.1f}%",
        "tahoe_paired_comparisons": int(metrics["tahoe_paired_comparisons"]),
        "tahoe_median_delta_r2_logfc": f"{metrics['tahoe_median_delta_r2_logfc']:.4f}",
        "lopo_pooled_pearson_deltaX": f"{metrics['lopo_pooled_pearson_deltaX']:.4f}",
        "pooled_training_pearson_deltaX": f"{metrics['pooled_training_pearson_deltaX']:.4f}",
        "lopo_strict_th226_osimertinib_pearson": f"{metrics['lopo_strict_th226_osimertinib_pearson']:.4f}",
        "emt_program_pred_obs_r_driver_matched": f"{metrics['emt_program_pred_obs_r_driver_matched']:.4f}",
        "th248_respiration_best_pearson": f"{metrics['th248_respiration_best_pearson']:.4f}",
    }


def check_headline_metrics(v: Verifier) -> dict:
    metrics = compute_snapshot_metrics()
    v.approx("sci-Plex OOD median logFC R2", float(metrics["sci_plex_ood_logfc_median"]), 0.5598996621968447)
    v.approx("Givinostat 10uM OOD logFC R2", float(metrics["givinostat_10uM_ood_logfc_r2"]), 0.8616553390034619)
    v.approx("Pracinostat 10uM OOD logFC R2", float(metrics["pracinostat_10uM_ood_logfc_r2"]), 0.9629517101870387)
    v.approx("Dacinostat 10uM OOD logFC R2", float(metrics["dacinostat_10uM_ood_logfc_r2"]), 0.9333268753437521)
    v.approx("OOD effect-magnitude Pearson r", float(metrics["ood_effect_magnitude_pearson_r"]), 0.9668338075594206)
    v.expect("Tahoe all-target CV model rows", int(metrics["tahoe_model_rows"]), 2920)
    v.expect("Tahoe all-target paired comparisons", int(metrics["tahoe_paired_comparisons"]), 1460)
    v.approx("Tahoe mutation win percent", float(metrics["tahoe_mutation_win_percent"]), 58.150684931506845)
    v.approx("Tahoe median delta R2 logFC", float(metrics["tahoe_median_delta_r2_logfc"]), 0.14982132980990748)
    v.approx("LOPO pooled driver/state/class Pearson DeltaX", float(metrics["lopo_pooled_pearson_deltaX"]), 0.3731921051141167)
    v.approx("EMT program pred-observed correlation", float(metrics["emt_program_pred_obs_r_driver_matched"]), 0.8246903480878546)
    v.approx("Pooled-training V2 Pearson DeltaX", float(metrics["pooled_training_pearson_deltaX"]), 0.15965660432140938)
    v.approx("Strict TH226 osimertinib Pearson DeltaX", float(metrics["lopo_strict_th226_osimertinib_pearson"]), 0.4155180896729396)
    v.approx("TH248 Respiration best Pearson", float(metrics["th248_respiration_best_pearson"]), 0.5341964834344761)
    if "sci_plex_morgan_ood_logfc_median" in metrics:
        v.approx("Morgan OOD median R2 logFC", float(metrics["sci_plex_morgan_ood_logfc_median"]), 0.5355902627268818)
    return compute_manifest_claims(metrics)


def check_panels(v: Verifier, panels_dir: pathlib.Path = PANELS_DIR) -> None:
    try:
        from figures.panels_v2.panel_registry import PANELS, PANELS_BY_STEM
    except ImportError:
        v.fail("panel registry import", "figures.panels_v2.panel_registry unavailable")
        return
    exports = 0
    captions = 0
    for spec in PANELS:
        stem_dir = panels_dir / spec.stem
        for ext in ("pdf", "png", "tiff"):
            exports += int(v.exists(stem_dir / f"{spec.filename}.{ext}"))
        cap = stem_dir / "captions" / f"{spec.filename}.md"
        captions += int(v.exists(cap))
    v.expect("standalone panel exports checked", exports, len(PANELS) * 3)
    v.expect("standalone panel captions checked", captions, len(PANELS))
    for stem in PANELS_BY_STEM:
        v.ok(f"panel index {stem}", "present" if v.exists(panels_dir / stem / "PANEL_INDEX.md") else "missing")


def check_figures(v: Verifier, main_dir: pathlib.Path, supp_dir: pathlib.Path, manifest_claims: dict) -> None:
    main_exports = 0
    main_captions = 0
    for stem in MAIN_STEMS:
        for ext in ("pdf", "png", "tiff"):
            main_exports += int(check_export_file(v, main_dir / f"{stem}.{ext}", ext))
        main_captions += int(check_caption_file(v, main_dir / f"{stem}_caption.md"))
    v.expect("main binary figure exports checked", main_exports, len(MAIN_STEMS) * 3)
    v.expect("main figure captions checked", main_captions, len(MAIN_STEMS))

    captions_path = main_dir / "MAIN_CAPTIONS_MANIFEST.json"
    if v.exists(captions_path):
        captions = json.loads(captions_path.read_text(encoding="utf-8"))["captions"]
        v.expect("main caption manifest order", captions, [f"{s}_caption.md" for s in MAIN_STEMS])

    assets_path = MADRIX_DIR / "MANUSCRIPT_ASSETS_MANIFEST.json"
    if v.exists(assets_path):
        assets = json.loads(assets_path.read_text(encoding="utf-8"))
        figure_dir = assets.get("main_figure_dir") or assets.get("cell_figure_dir")
        v.expect("asset main figure dir", figure_dir, rel(main_dir))
        v.expect("asset PDF order", assets["figures_pdf"], [f"{s}.pdf" for s in MAIN_STEMS])
        v.expect("asset caption order", assets["captions_md"], [f"{s}_caption.md" for s in MAIN_STEMS])
        v.expect("asset key CSV order", assets.get("key_csvs"), EXPECTED_ASSET_KEY_CSVS)
        v.expect("asset manuscript text order", assets.get("manuscript_text"), EXPECTED_ASSET_TEXT)
        v.expect("asset quantitative claims", assets.get("quantitative_claims"), manifest_claims)
        for ref in EXPECTED_ASSET_KEY_CSVS + EXPECTED_ASSET_TEXT:
            v.exists(MADRIX_DIR / ref)

    supp_exports = 0
    for stem in SUPPLEMENTARY_STEMS:
        for ext in ("pdf", "png", "tiff"):
            supp_exports += int(check_export_file(v, supp_dir / f"{stem}.{ext}", ext))
    v.expect("supplementary binary figure exports checked", supp_exports, len(SUPPLEMENTARY_STEMS) * 3)

    supp_manifest = supp_dir / "SUPPLEMENTARY_FIGURES_MANIFEST.md"
    if v.exists(supp_manifest):
        stems = [line.split("`")[1] for line in supp_manifest.read_text(encoding="utf-8").splitlines() if line.startswith("- `")]
        v.expect("supplementary graphical manifest order", stems, SUPPLEMENTARY_STEMS)


def check_exploration(v: Verifier, exploration_dir: pathlib.Path) -> None:
    summary_path = exploration_dir / "dataset_summary.csv"
    if v.exists(summary_path):
        summary = pd.read_csv(summary_path).set_index("dataset")
        v.expect("exploration dataset summary rows", list(summary.index), list(EXPECTED_DATASET_SUMMARY))
        for dataset, expected in EXPECTED_DATASET_SUMMARY.items():
            if dataset not in summary.index:
                continue
            row = summary.loc[dataset]
            observed = {}
            for key, value in expected.items():
                if isinstance(value, int):
                    observed[key] = int(row[key])
                else:
                    observed[key] = str(row[key])
            v.expect(f"exploration dataset summary {dataset}", observed, expected)

    primary_dir = exploration_dir / "primary"
    v.exists(primary_dir)
    exploration_exports = 0
    exploration_captions = 0
    for stem in EXPLORATION_STEMS:
        for ext in ("pdf", "png", "tiff"):
            exploration_exports += int(check_export_file(v, primary_dir / f"{stem}.{ext}", ext))
        exploration_captions += int(check_caption_file(v, primary_dir / f"{stem}_caption.md"))
    v.expect("exploration binary figure exports checked", exploration_exports, len(EXPLORATION_STEMS) * 3)
    v.expect("exploration figure captions checked", exploration_captions, len(EXPLORATION_STEMS))

    files = {path.name for path in primary_dir.glob("fig_E*.pdf")}
    expected_files = {f"{stem}.pdf" for stem in EXPLORATION_STEMS}
    extra = sorted(files - expected_files)
    v.expect("exploration active PDF set", sorted(files), sorted(expected_files))
    if extra:
        v.fail("unexpected exploration PDFs", ", ".join(extra))

    root_pdfs = sorted(path.name for path in exploration_dir.glob("fig_E*.pdf"))
    v.expect("exploration root has no figure PDFs", root_pdfs, [])

def is_external_link(target: str) -> bool:
    return bool(re.match(r"^[A-Za-z][A-Za-z0-9+.-]*:", target))


def resolve_cpa_ref(ref: str) -> pathlib.Path:
    if ref.startswith("madrix/") or ref.startswith("datasets/") or ref.startswith("docs/"):
        return ROOT / ref
    return MADRIX_DIR / ref


def markdown_files() -> list[pathlib.Path]:
    files: list[pathlib.Path] = []
    for root in MARKDOWN_ROOTS:
        if root.exists():
            files.extend(sorted(root.rglob("*.md")))
    return files


def markdown_and_notebook_files() -> list[pathlib.Path]:
    files: list[pathlib.Path] = []
    for root in MARKDOWN_ROOTS:
        if root.exists():
            files.extend(sorted(root.rglob("*.md")))
            files.extend(sorted(root.rglob("*.ipynb")))
    return files


def first_markdown_context(path: pathlib.Path, text: str) -> str:
    if path.suffix != ".ipynb":
        return text[:3000]
    try:
        nb = json.loads(text)
    except json.JSONDecodeError:
        return text[:3000]
    for cell in nb.get("cells", []):
        if cell.get("cell_type") == "markdown":
            source = cell.get("source", "")
            return "".join(source) if isinstance(source, list) else str(source)
    return ""


def check_markdown_links(v: Verifier) -> None:
    link_re = re.compile(r"\[[^\]]+\]\(([^)]+)\)")
    checked = 0
    missing: list[str] = []
    for path in markdown_files():
        text = path.read_text(encoding="utf-8", errors="ignore")
        for match in link_re.finditer(text):
            target = match.group(1).strip()
            if not target or target.startswith("#") or is_external_link(target):
                continue
            target = target.split("#", 1)[0]
            if not target:
                continue
            if target.startswith("<") and target.endswith(">"):
                target = target[1:-1]
            checked += 1
            if not (path.parent / target).resolve().exists():
                missing.append(f"{rel(path)} -> {target}")
    v.expect("markdown relative links checked", checked, 89)
    if missing:
        v.fail("missing markdown links", "; ".join(missing))
    else:
        v.ok("missing markdown links", "0")


def check_referenced_python_scripts(v: Verifier) -> None:
    script_re = re.compile(r"\bmadrix/[A-Za-z0-9_./-]+\.py\b")
    scripts: set[pathlib.Path] = set()
    for path in markdown_files():
        for raw in script_re.findall(path.read_text(encoding="utf-8", errors="ignore")):
            scripts.add(ROOT / raw)
    missing = sorted(rel(path) for path in scripts if not path.exists())
    v.expect("referenced python scripts checked", len(scripts), 61)
    if missing:
        v.fail("missing referenced python scripts", "; ".join(missing))
    else:
        v.ok("missing referenced python scripts", "0")


def check_stale_reference_context(v: Verifier) -> None:
    flagged: list[str] = []
    unmarked: list[str] = []
    for path in markdown_and_notebook_files():
        text = path.read_text(encoding="utf-8", errors="ignore")
        if not any(term in text for term in STALE_REFERENCE_TERMS):
            continue
        flagged.append(rel(path))
        context = first_markdown_context(path, text)
        if not any(marker in context for marker in STALE_REFERENCE_CONTEXT_MARKERS):
            unmarked.append(rel(path))
    v.expect("stale-reference files checked", len(flagged), 10)
    if unmarked:
        v.fail("unmarked stale-reference files", "; ".join(unmarked))
    else:
        v.ok("unmarked stale-reference files", "0")


def check_text_claims(v: Verifier) -> None:
    stale_phrases = [
        "Five-figure map",
        "five main figures",
        "Figure 1-5",
        "Figures 1-5",
        "Median |program delta|",
        "off-diagonal logFC R² near zero",
        "off-diagonal logFC R2 near zero",
        "off-diagonal transfer matrix near zero",
        "fig1–3",
        "fig1-3",
        "OOD median ≈",
        "logFC R² ≈",
        "~41k",
        "≈ +0.56",
        "≈ 0.86",
        "≈ −0.28",
        "r ≈ 0.97",
        "r = 0.97",
        "r=0.97",
        "r=0.967",
        "Pearson r = 0.97",
        "r = {r:.2f}",
        "Givinostat **0.86**",
        "R² = **0.86**",
        "OOD logFC R² 0.86)",
        "Trametinib (MEK/KRAS, −0.28)",
        "R² = **−0.28**",
        "→ −0.28",
        "Quisinostat ~0.83",
        "Belinostat ~0.81",
        "Barasertib ~0.88",
        "Danusertib ~0.72",
        "HSP90, ≈−0.17 / ~0",
        "OOD logFC R² median +0.56",
        "median +0.56",
        "OOD median logFC R² 0.56",
        "r ≈ 0.83",
        "Pearson ΔX **0.37**",
        "Pearson ΔX **0.42**",
        "median Pearson ΔX 0.37 vs 0.16",
        "median Pearson ΔX is 0.37 versus 0.16",
        "Pearson ΔX = 0.42",
        "4,586 genes",
        "Figure 1 of 5",
        "Figure 2 of 5",
        "Figure 3 of 5",
        "Fig 4–5",
        "about 0.922",
        "about 0.236",
        "about -5.4",
        "about -5.422",
        "Build all data-exploration figures (E1 mutation, E2 drugs, E3 expression)",
        "Produces two one-panel Cell-style figures",
        "Plot E2 drug characterization",
    ]
    for path, expected_strings in TEXT_CLAIM_EXPECTATIONS.items():
        if not v.exists(path):
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        missing = [value for value in expected_strings if value not in text]
        if missing:
            v.fail(f"text claims {rel(path)}", "missing " + ", ".join(missing))
        else:
            v.ok(f"text claims {rel(path)}", "canonical values present")
        stale = [phrase for phrase in stale_phrases if phrase in text]
        if stale:
            v.fail(f"stale figure wording {rel(path)}", ", ".join(stale))

    for path in [MADRIX_DIR / "MANUSCRIPT_RESULTS_DRAFT.md", MADRIX_DIR / "RESULTS_SECTIONS_CELL.md"]:
        if not path.exists():
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        headings = re.findall(r"^## Figure ([1-6]) \|", text, flags=re.MULTILINE)
        v.expect(f"figure headings {rel(path)}", headings, ["1", "2", "3", "4", "5", "6"])


def check_report_artifact_refs(v: Verifier) -> None:
    project = MADRIX_DIR / "PROJECT_REPORT.md"
    if v.exists(project):
        missing = [ref for ref in EXPECTED_PROJECT_REPORT_KEY_FILES if not resolve_cpa_ref(ref).exists()]
        if missing:
            v.fail("project report key files", "; ".join(missing))
        else:
            v.ok("project report key files", str(len(EXPECTED_PROJECT_REPORT_KEY_FILES)))

    supp = MADRIX_DIR / "SUPPLEMENTARY_FIGURES_CELL.md"
    if not v.exists(supp):
        return
    text = supp.read_text(encoding="utf-8", errors="ignore")
    refs = []
    for ref in re.findall(r"`([^`]+)`", text):
        if ref.startswith("results/") or ref.startswith(("TAHOE_", "TISSUE_")):
            refs.append(ref)
    missing = [ref for ref in refs if not resolve_cpa_ref(ref).exists()]
    v.expect("supplementary artifact refs checked", len(refs), 34)
    if missing:
        v.fail("missing supplementary artifact refs", "; ".join(missing))
    else:
        v.ok("missing supplementary artifact refs", "0")


def check_cleanup(v: Verifier) -> None:
    present = sorted(rel(path) for path in EXPIRED_ARTIFACT_PATHS if path.exists())
    v.ok("expired artifact paths checked", str(len(EXPIRED_ARTIFACT_PATHS)))
    if present:
        v.fail("expired artifacts still present", "; ".join(present))
    else:
        v.ok("expired artifacts absent", "0")

    generated: list[str] = []
    for root in GENERATED_CACHE_ROOTS:
        if not root.exists():
            continue
        generated.extend(rel(path) for path in root.rglob(".DS_Store"))
        generated.extend(rel(path) for path in root.rglob("__pycache__") if path.is_dir())
        generated.extend(rel(path) for path in root.rglob("*.pyc"))
    generated = sorted(set(generated))
    if generated:
        v.fail("generated cache artifacts present", "; ".join(generated))
    else:
        v.ok("generated cache artifacts absent", "0")


def main() -> int:
    args = parse_args()
    main_dir = (args.cell_dir or args.main_dir).resolve()
    args.supp_dir = args.supp_dir.resolve()
    args.exploration_dir = args.exploration_dir.resolve()
    v = Verifier()
    check_h5ads(v)
    check_result_tables(v)
    manifest_claims = check_headline_metrics(v)
    check_panels(v, PANELS_DIR)
    check_figures(v, main_dir, args.supp_dir, manifest_claims)
    check_exploration(v, args.exploration_dir)
    check_markdown_links(v)
    check_referenced_python_scripts(v)
    check_stale_reference_context(v)
    check_text_claims(v)
    check_report_artifact_refs(v)
    check_cleanup(v)
    if v.failures:
        print(f"\n{len(v.failures)} verification check(s) failed.")
        return 1
    print("\nAll result snapshot checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
