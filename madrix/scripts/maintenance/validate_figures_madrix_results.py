#!/usr/bin/env python3
"""Validate the canonical Figures_MADRIX result contract."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import nbformat
import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader


from madrix.scripts.common.paths import REPO_ROOT
from madrix.scripts.common import figures_madrix_notebook_utils as u

ROOT = REPO_ROOT
RESULTS = ROOT / "madrix" / "results"


def close(actual: float, expected: float, tolerance: float = 1e-9) -> None:
    assert abs(actual - expected) <= tolerance, (actual, expected)


def validate_notebooks() -> None:
    for figure, section in {
        2: "01_data_exploration",
        3: "02_modeling_performance",
        4: "03_clinical_comutation",
        5: "04_scrna_biology",
    }.items():
        path = RESULTS / section / f"Figure{figure}_generation.ipynb"
        notebook = nbformat.read(path, as_version=4)
        assert notebook.metadata.kernelspec.display_name == "cpa"
        code = "\n".join(cell.source for cell in notebook.cells if cell.cell_type == "code")
        assert not any(token in code for token in ("requests.", "urlopen(", "http://", "https://"))
        errors = [
            output
            for cell in notebook.cells
            if cell.cell_type == "code"
            for output in cell.get("outputs", [])
            if output.output_type == "error"
        ]
        assert not errors, (path, errors)
        assert any(cell.get("outputs") for cell in notebook.cells if cell.cell_type == "code")


def validate_inputs() -> dict[str, float]:
    f2 = RESULTS / "01_data_exploration" / "figure_inputs"
    mutation = pd.read_csv(f2 / "mutation_oncoprint.csv")
    coords = pd.read_csv(f2 / "tahoe_expression_umap.csv.gz")
    moa = pd.read_csv(f2 / "drug_moa_counts.csv")
    assert mutation.cell_line.nunique() == 15 and len(mutation) == 15
    assert len(coords) == 40707 and coords.cell_line.nunique() == 15
    assert set(moa.dataset) == {"Tahoe-100M", "sci-Plex 3"}
    assert np.isfinite(coords[["umap_1", "umap_2", "driver_burden"]].to_numpy()).all()

    f3 = RESULTS / "02_modeling_performance" / "figure_inputs"
    cv = pd.read_csv(f3 / "tahoe15_fewshot_cv.csv")
    transfer = pd.read_csv(f3 / "transfer_matrix.csv")
    canonical = u.canonical_fewshot(cv)
    assert canonical.target_line.nunique() == 14
    assert set(canonical.model) == {"free", "mutation"}
    assert transfer.src.nunique() == transfer.tgt.nunique() == 14 and len(transfer) == 196
    assert np.isfinite(canonical[["r2_mean_all", "r2_mean_deg"]].to_numpy()).all()
    f3_medians = {}
    for metric in ("r2_mean_all", "r2_mean_deg"):
        values = u.fewshot_summary(cv, metric).groupby("model").value.median()
        for model in ("free", "mutation"):
            f3_medians[f"figure3_{metric}_{model}_median"] = float(values[model])
    close(f3_medians["figure3_r2_mean_all_free_median"], 0.8402291175507406)
    close(f3_medians["figure3_r2_mean_all_mutation_median"], 0.8641689450967023)
    close(f3_medians["figure3_r2_mean_deg_free_median"], 0.8311902217024346)
    close(f3_medians["figure3_r2_mean_deg_mutation_median"], 0.7847515394395385)

    f4 = RESULTS / "03_clinical_comutation" / "figure_inputs"
    cases = pd.read_csv(f4 / "tcga_survival_cases.csv.gz")
    levels = pd.read_csv(f4 / "cisplatin_priority_gene_levels.csv")
    assert set(cases.cohort_source) == {"open", "full_site"}
    assert levels.gene_symbol.nunique() == 13 and levels.line.nunique() == 9
    assert np.isfinite(cases[["os_time_years", "os_event"]].to_numpy()).all()
    opened = cases[(cases.cohort_source == "open") & cases.in_maf]
    kras = opened[opened.kras_mut]
    full = cases[(cases.cohort_source == "full_site") & cases.in_maf]
    drug = cases[cases.cohort_source == "full_site"]
    clinical_groups = {
        "tp53": [opened[opened.tp53_mut], opened[~opened.tp53_mut]],
        "kras_tp53": [kras[kras.tp53_mut], kras[~kras.tp53_mut]],
        "drug": [drug[drug.cisplatin], drug[drug.carboplatin], drug[drug.paclitaxel]],
        "cisplatin_kras_tp53": [
            full[full.cisplatin & full.kras_mut & full.tp53_mut],
            full[full.cisplatin & full.kras_mut & ~full.tp53_mut],
        ],
    }
    assert {name: [len(group) for group in groups] for name, groups in clinical_groups.items()} == {
        "tp53": [869, 501],
        "kras_tp53": [91, 150],
        "drug": [174, 153, 79],
        "cisplatin_kras_tp53": [12, 17],
    }
    f4_p = {f"figure4_{name}_logrank_p": u._logrank(groups) for name, groups in clinical_groups.items()}
    close(f4_p["figure4_tp53_logrank_p"], 0.25365199954253914)
    close(f4_p["figure4_kras_tp53_logrank_p"], 0.6081231990588338)
    close(f4_p["figure4_drug_logrank_p"], 0.6481841088450238)
    close(f4_p["figure4_cisplatin_kras_tp53_logrank_p"], 0.5777344955638353)

    f5 = RESULTS / "04_scrna_biology" / "figure_inputs"
    embedding = pd.read_csv(f5 / "maynard_osi_embeddings_coords.csv.gz")
    pred = pd.read_csv(f5 / "maynard_osi_pred_vs_obs.csv.gz")
    survival = pd.read_csv(f5 / "gdc_expression_survival_cases.csv.gz")
    assert len(embedding) == 5923 and embedding.patient_id.nunique() == 8
    assert "TH226" in set(embedding.patient_id)
    pearson = float(pred[["pred_log2fc", "obs_log2fc_TN_to_RD"]].corr().iloc[0, 1])
    close(pearson, 0.39945113215408556)
    f5_p = {}
    expected = {
        "PTN": ([749, 759], 0.055496009858687516),
        "DIAPH3": ([761, 747], 0.007662436429294342),
        "VCAN": ([763, 745], 0.048792621153323716),
    }
    for gene, (sizes, expected_p) in expected.items():
        frame = survival[survival.gene_symbol == gene]
        groups = [frame[frame.expression_group == "Low"], frame[frame.expression_group == "High"]]
        assert [len(group) for group in groups] == sizes
        value = u._logrank(groups)
        close(value, expected_p)
        f5_p[f"figure5_{gene.lower()}_logrank_p"] = value
    return {**f3_medians, **f4_p, "figure5_pred_obs_pearson_r": pearson, **f5_p}


def validate_outputs() -> None:
    expected_counts = {2: 4, 3: 6, 4: 7, 5: 8}
    sections = {
        2: "01_data_exploration",
        3: "02_modeling_performance",
        4: "03_clinical_comutation",
        5: "04_scrna_biology",
    }
    for figure, count in expected_counts.items():
        directory = RESULTS / sections[figure] / "figures" / f"Figure{figure}" / "panels"
        pdfs, pngs = sorted(directory.glob("*.pdf")), sorted(directory.glob("*.png"))
        assert len(pdfs) == len(pngs) == count
        assert {path.stem for path in pdfs} == {path.stem for path in pngs}
        for pdf in pdfs:
            assert pdf.stat().st_size > 1000 and len(PdfReader(pdf).pages) == 1
        for png in pngs:
            with Image.open(png) as image:
                image.verify()


def validate_manifest() -> None:
    manifest = json.loads((RESULTS / "FIGURE_MANIFEST.json").read_text())
    panel_count = 0
    for figure in manifest["figures"].values():
        assert (RESULTS / figure["reference"]).exists()
        assert (RESULTS / figure["notebook"]).exists()
        for panel in figure["panels"].values():
            panel_count += 1
            for rel in panel["inputs"] + panel["outputs"]:
                assert (RESULTS / rel).exists(), rel
            for rel in panel["upstream"]:
                assert (ROOT / rel).exists(), rel
    assert panel_count == 25
    expected_top = {
        "README.md", "FIGURE_MANIFEST.json", "Figures_MADRIX", "01_data_exploration",
        "02_modeling_performance", "03_clinical_comutation", "04_scrna_biology",
    }
    assert {path.name for path in RESULTS.iterdir()} == expected_top
    assert not list(RESULTS.rglob(".DS_Store"))


def main() -> None:
    argparse.ArgumentParser(description=__doc__).parse_args()
    validate_notebooks()
    metrics = validate_inputs()
    validate_outputs()
    validate_manifest()
    print(json.dumps({"status": "ok", "validated_panels": 25, "metrics": metrics}, indent=2))


if __name__ == "__main__":
    main()
