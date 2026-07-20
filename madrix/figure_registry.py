"""Canonical figure stems and output directories for manuscript exports."""

from __future__ import annotations

import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIGURES = ROOT / "madrix" / "results" / "figures"
MAIN_DIR = FIGURES / "main"
SUPP_DIR = FIGURES / "supplementary"

# Main manuscript figures (Section 0 overview + Acts 1–3)
MAIN_STEMS = [
    "sec0_architecture",
    "sec1_sciplex_chemistry",
    "sec2_tahoe_genotype",
    "sec3a_maynard_cohort",
    "sec3b_maynard_lopo",
    "sec3c_maynard_driver",
]

# Supplementary figures grouped by manuscript section
SUPPLEMENTARY_STEMS = [
    "sec1_supp_eval_accuracy",
    "sec1_supp_leaderboard",
    "sec1_supp_ood_screen",
    "sec1_supp_split_benchmark",
    "sec1_supp_effect_size",
    "sec1_supp_pathway_enrichment",
    "sec1_supp_representation_ablation",
    "sec2_supp_perline",
    "sec2_supp_transfer_matrix",
    "sec2_supp_fewshot_mutation",
    "sec2_supp_latent_umap",
]

# Retired stems removed from disk (legacy notebook exports, out-of-story figures)
RETIRED_STEMS = [
    "fig1_architecture",
    "sciplex_cell_figure",
    "tahoe15_cv_figure",
    "maynard_scrna_story",
    "maynard_lopo_tissue_validation",
    "maynard_tissue_v2_celltype_driver",
    "fig2_eval_accuracy",
    "fig_cs1_leaderboard",
    "fig_cs2_givinostat_hdac",
    "fig_cs3_trametinib_kras",
    "fig_cs4_counterfactual",
    "fig_tahoe_T3_perline",
    "fig_M1_transfer_matrix",
    "fig_M2_fewshot_mutation",
    "fig1_train_dynamics",
    "fig3_eval_latent",
    "fig_tahoe_T1_overview",
    "fig_M3_response_landscape",
]

MAIN_STEM_MIGRATION = {
    "fig1_architecture": "sec0_architecture",
    "sciplex_cell_figure": "sec1_sciplex_chemistry",
    "tahoe15_cv_figure": "sec2_tahoe_genotype",
    "maynard_scrna_story": "sec3a_maynard_cohort",
    "maynard_lopo_tissue_validation": "sec3b_maynard_lopo",
    "maynard_tissue_v2_celltype_driver": "sec3c_maynard_driver",
}

SUPP_STEM_MIGRATION = {
    "fig2_eval_accuracy": "sec1_supp_eval_accuracy",
    "fig_cs1_leaderboard": "sec1_supp_leaderboard",
    "fig_cs4_counterfactual": "sec1_supp_ood_screen",
    "fig_tahoe_T3_perline": "sec2_supp_perline",
    "fig_M1_transfer_matrix": "sec2_supp_transfer_matrix",
    "fig_M2_fewshot_mutation": "sec2_supp_fewshot_mutation",
}

FIGURE_EXTENSIONS = ("pdf", "png", "tiff", "tif")
