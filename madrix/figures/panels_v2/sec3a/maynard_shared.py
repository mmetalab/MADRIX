"""Shared Maynard cohort data loading for sec3a panels."""

from __future__ import annotations

import pathlib
from collections import OrderedDict
from functools import lru_cache

import numpy as np
import pandas as pd
import scanpy as sc

from plot_maynard_scrna_story_figure import (
    CANONICAL_MARKERS,
    MALIGNANT_PROGRAMS,
    COLOR_POOL,
    as_dense_gene_matrix,
    choose_marker_genes,
    compute_cell_program_scores,
    compute_group_expression,
    finite_umap_obs,
    gene_symbol_map,
    major_categories,
    ordered_counts,
    rank_markers,
    short_label,
)

ROOT = pathlib.Path(__file__).resolve().parents[4]
DEFAULT_V2 = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready_v2.h5ad"
DEFAULT_RAW = ROOT / "datasets" / "tissue_maynard" / "maynard2020_3ca_raw.h5ad"


@lru_cache(maxsize=1)
def load_cohort_context(min_cells: int = 20, max_cell_types: int = 10, max_marker_genes: int = 18):
    v2 = sc.read_h5ad(DEFAULT_V2, backed="r")
    raw = sc.read_h5ad(DEFAULT_RAW, backed="r")
    obs = v2.obs.copy()
    obs = finite_umap_obs(obs)
    patient_col = "patient_id" if "patient_id" in obs.columns else "sample_id"
    obs["cell_type_clean_plot"] = major_categories(obs["cell_type_clean"], min_cells, max_cell_types)
    cell_groups = list(ordered_counts(obs["cell_type_clean_plot"], exclude={"Other", "unknown", "nan"}))
    cell_deg = rank_markers(DEFAULT_RAW, obs, "cell_type_clean_plot", cell_groups, min_cells, 3)
    marker_genes, _, _ = choose_marker_genes(gene_symbol_map(raw), cell_deg, max_marker_genes)
    mean_df, pct_df, plotted = compute_group_expression(raw, obs, "cell_type_clean_plot", cell_groups, marker_genes)
    mal_mask = obs["cell_type_clean"].astype(str) == "Malignant"
    cell_program_scores = compute_cell_program_scores(raw, obs, mal_mask, MALIGNANT_PROGRAMS)
    return {
        "obs": obs,
        "patient_col": patient_col,
        "mean_df": mean_df,
        "pct_df": pct_df,
        "plotted_markers": plotted,
        "cell_program_scores": cell_program_scores,
        "canonical_markers": CANONICAL_MARKERS,
        "programs": ["EMT", "Alveolar", "IFN/MHC", "Cell cycle"],
    }


def category_colors(categories: list[str]) -> dict[str, str]:
    return {cat: COLOR_POOL[i % len(COLOR_POOL)] for i, cat in enumerate(categories)}
