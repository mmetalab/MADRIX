#!/usr/bin/env python3
"""Figure E3 response UMAPs for sci-Plex 3 and Tahoe-100M.

Primary build writes joint Tahoe+sci-Plex mutation-context response UMAP. Each point is a pseudobulk drug-response vector:
mean(log-normalized treated cells) - mean(log-normalized matched controls).

Pass ``--include-supporting`` to also write non-primary response UMAP variants.
"""

from __future__ import annotations

import argparse
import pathlib
import textwrap

from matplotlib import colors as mcolors
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from cell_figure_style import (
    EXPLORATION_ANNOTATION_PT,
    EXPLORATION_FONT_PT,
    OKABE_ITO,
    cell_figsize,
    nature_figsize,
    save_cell_figure,
    set_cell_style,
)
from exploration_umap_utils import (
    MUTATION_CONTEXT_COLORS,
    compact_line_umap_coords,
    gene_mask_by_response_variance,
    label_centroids,
    run_umap,
    run_umap_fit_project,
    shared_gene_column_map,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_SCIPLEX = ROOT / "datasets" / "sciplex3_a549_cpa.h5ad"
DEFAULT_TAHOE = ROOT / "datasets" / "tahoe_lung_full.h5ad"
DEFAULT_OUTDIR = ROOT / "datasets" / "exploration" / "primary"

SCIPLEX_KEY_MOA = [
    "Epigenetic regulation",
    "Cell cycle regulation",
    "JAK/STAT signaling",
    "Tyrosine kinase signaling",
    "DNA damage & DNA repair",
    "HIF signaling",
    "Antioxidant",
    "Vehicle",
]

SCIPLEX_MOA_COLORS = {
    "Epigenetic regulation": OKABE_ITO["orange"],
    "Cell cycle regulation": OKABE_ITO["green"],
    "JAK/STAT signaling": OKABE_ITO["blue"],
    "Tyrosine kinase signaling": OKABE_ITO["reddish_purple"],
    "DNA damage & DNA repair": OKABE_ITO["vermillion"],
    "HIF signaling": OKABE_ITO["sky_blue"],
    "Antioxidant": OKABE_ITO["yellow"],
    "Vehicle": "#666666",
    "Other MOA": "#D9D9D9",
}

SCIPLEX_TARGET_FAMILIES = [
    "HDAC",
    "JAK",
    "Aurora kinase",
    "PARP",
    "HIF",
    "MEK",
    "DNMT",
    "Topoisomerase",
    "DNA/RNA synthesis",
    "RTK/EGFR",
    "Sirtuin",
    "Epigenetic reader",
]

SCIPLEX_TARGET_COLORS = {
    "HDAC": OKABE_ITO["orange"],
    "JAK": OKABE_ITO["blue"],
    "Aurora kinase": OKABE_ITO["green"],
    "PARP": OKABE_ITO["reddish_purple"],
    "HIF": OKABE_ITO["sky_blue"],
    "MEK": OKABE_ITO["vermillion"],
    "DNMT": "#8A63D2",
    "Topoisomerase": "#B8860B",
    "DNA/RNA synthesis": "#1B9E77",
    "RTK/EGFR": "#6A3D9A",
    "Sirtuin": "#A6761D",
    "Epigenetic reader": "#E7298A",
    "Other target": "#D9D9D9",
}

SCIPLEX_PATHWAY2 = [
    "Histone deacetylation",
    "JAK kinase activity",
    "Aurora kinase activity",
    "RTK activity",
    "ADP-rybosilation",
    "Histone methylation",
    "DNA methylation",
    "Nucleotide analog",
    "Antioxidant",
    "Bromodomain",
    "HIF prolyl-hydroxylation",
]

SCIPLEX_PATHWAY2_COLORS = {
    "Histone deacetylation": OKABE_ITO["orange"],
    "JAK kinase activity": OKABE_ITO["blue"],
    "Aurora kinase activity": OKABE_ITO["green"],
    "RTK activity": OKABE_ITO["reddish_purple"],
    "ADP-rybosilation": OKABE_ITO["vermillion"],
    "Histone methylation": OKABE_ITO["sky_blue"],
    "DNA methylation": "#8A63D2",
    "Nucleotide analog": "#B8860B",
    "Antioxidant": OKABE_ITO["yellow"],
    "Bromodomain": "#E7298A",
    "HIF prolyl-hydroxylation": "#1B9E77",
    "Other pathway": "#D9D9D9",
}

SPLIT_COLORS = {
    "train": "#777777",
    "valid": OKABE_ITO["sky_blue"],
    "ood": OKABE_ITO["vermillion"],
}

PROGRAM_GENESETS = {
    "Cell cycle": ["MKI67", "TOP2A", "PCNA", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "CDK1", "CCNB1", "CCNB2", "AURKA", "AURKB"],
    "Apoptosis": ["BAX", "BAK1", "BBC3", "PMAIP1", "CASP3", "CASP7", "CASP8", "FAS", "TNFRSF10B", "BCL2L11"],
    "DNA damage/p53": ["CDKN1A", "MDM2", "GADD45A", "DDB2", "XPC", "RRM2B", "BBC3", "BTG2", "SESN1", "TP53I3"],
    "Hypoxia": ["HIF1A", "VEGFA", "CA9", "SLC2A1", "ENO1", "LDHA", "PGK1", "BNIP3", "NDRG1", "EGLN1"],
    "IFN/stress": ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2", "STAT1", "IRF7", "DDX58"],
    "EMT": ["VIM", "FN1", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "CDH2", "ITGA5", "MMP2"],
}

TAHOE_KEY_MOA = [
    "DNA synthesis/repair inhibitor",
    "Other TK inhibitor",
    "Cyclooxygenase inhibitor",
    "JAK/STAT inhibitor",
    "Adrenoceptor agonist",
    "EGFR/ERBB inhibitor",
    "MTOR inhibitor",
    "HDAC inhibitor",
    "Microtubule inhibitor",
]

TAHOE_MOA_COLORS = {
    "DNA synthesis/repair inhibitor": OKABE_ITO["blue"],
    "Other TK inhibitor": OKABE_ITO["orange"],
    "Cyclooxygenase inhibitor": OKABE_ITO["green"],
    "JAK/STAT inhibitor": OKABE_ITO["reddish_purple"],
    "Adrenoceptor agonist": OKABE_ITO["sky_blue"],
    "EGFR/ERBB inhibitor": OKABE_ITO["vermillion"],
    "MTOR inhibitor": "#8A63D2",
    "HDAC inhibitor": "#B8860B",
    "Microtubule inhibitor": "#1B9E77",
    "Other MOA": "#BDBDBD",
    "Unannotated": "#E8E8E8",
}

ACRONYMS = {
    "adp": "ADP",
    "dna": "DNA",
    "egfr": "EGFR",
    "erbb": "ERBB",
    "hdac": "HDAC",
    "hif": "HIF",
    "jak": "JAK",
    "moa": "MOA",
    "mtor": "mTOR",
    "stat": "STAT",
    "tk": "TK",
}

SPELLING_FIXES = {
    "activitiy": "Activity",
    "lypoxigenase": "Lipoxygenase",
    "rybosilation": "Ribosylation",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot response-level E3 UMAPs.")
    p.add_argument("--sciplex", type=pathlib.Path, default=DEFAULT_SCIPLEX)
    p.add_argument("--tahoe", type=pathlib.Path, default=DEFAULT_TAHOE)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--min-cells-sciplex", type=int, default=20)
    p.add_argument("--min-cells-tahoe", type=int, default=5)
    p.add_argument("--include-supporting", action="store_true", help="Also write non-primary response UMAP variants.")
    p.add_argument("--stem-joint-mutation", default="fig_E3_joint_response_mutation_umap")
    p.add_argument("--stem-tahoe-mutation", default="fig_E3_tahoe_response_mutation_umap")
    p.add_argument("--stem-sciplex-dose", default="fig_E3_sciplex_response_dose_time_umap")
    p.add_argument("--stem-sciplex", default="fig_E3_sciplex_response_moa_umap")
    p.add_argument("--stem-sciplex-target", default="fig_E3_sciplex_response_target_umap")
    p.add_argument("--stem-sciplex-strength", default="fig_E3_sciplex_response_strength_umap")
    p.add_argument("--stem-sciplex-trajectory", default="fig_E3_sciplex_response_dose_trajectory_umap")
    p.add_argument("--stem-sciplex-time-facet", default="fig_E3_sciplex_response_time_facet_umap")
    p.add_argument("--stem-sciplex-split", default="fig_E3_sciplex_response_split_umap")
    p.add_argument("--stem-sciplex-pathway2", default="fig_E3_sciplex_response_pathway2_umap")
    p.add_argument("--stem-sciplex-programs", default="fig_E3_sciplex_response_program_scores_umap")
    p.add_argument("--stem-tahoe-moa", default="fig_E3_tahoe_response_moa_umap")
    p.add_argument("--stem-tahoe-line-centered", default="fig_E3_tahoe_response_line_centered_moa_umap")
    return p.parse_args()


def format_moa_label(label: str) -> str:
    def fmt_piece(piece: str) -> str:
        lower = piece.lower()
        if lower in SPELLING_FIXES:
            return SPELLING_FIXES[lower]
        if lower in ACRONYMS:
            return ACRONYMS[lower]
        return lower.capitalize()

    def fmt_token(token: str) -> str:
        if "/" in token:
            return "/".join(fmt_token(part) for part in token.split("/"))
        if "-" in token:
            return "-".join(fmt_token(part) for part in token.split("-"))
        return fmt_piece(token)

    return " ".join(fmt_token(token) for token in str(label).split())


def short_label(value: object, max_len: int = 28) -> str:
    text = str(value).replace("_", " ").strip()
    return text if len(text) <= max_len else text[: max_len - 1] + "."


def short_drug_label(value: object, max_len: int = 18) -> str:
    text = str(value).split(" (", maxsplit=1)[0].strip()
    return short_label(text, max_len=max_len)


def wrapped_label(value: object, width: int = 18) -> str:
    return "\n".join(textwrap.wrap(str(value), width=width, break_long_words=False))


def target_family(value: object) -> str:
    text = str(value).lower()
    if "hdac" in text:
        return "HDAC"
    if "jak" in text:
        return "JAK"
    if "aurora" in text:
        return "Aurora kinase"
    if "parp" in text:
        return "PARP"
    if "hif" in text:
        return "HIF"
    if "mek" in text:
        return "MEK"
    if "dna methyltransferase" in text:
        return "DNMT"
    if "topoisomerase" in text:
        return "Topoisomerase"
    if "dna/rna synthesis" in text:
        return "DNA/RNA synthesis"
    if any(token in text for token in ["egfr", "her2", "vegfr", "fgfr", "rtk", "c-met", "c-ret", "bcr-abl", "tyrosine kinase"]):
        return "RTK/EGFR"
    if "sirtuin" in text:
        return "Sirtuin"
    if "epigenetic reader" in text or "bromodomain" in text:
        return "Epigenetic reader"
    return "Other target"


def lognorm_matrix(adata: sc.AnnData) -> sparse.csr_matrix | np.ndarray:
    adata = adata.copy()
    adata.X = adata.layers["counts"].copy() if "counts" in adata.layers else adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata.X.tocsr() if sparse.issparse(adata.X) else np.asarray(adata.X)


def row_mean(matrix: sparse.csr_matrix | np.ndarray, idx: np.ndarray) -> np.ndarray:
    mean = matrix[idx].mean(axis=0)
    return np.asarray(mean).ravel()


def response_umap(
    vectors: np.ndarray,
    seed: int = 0,
    *,
    top_k_genes: int | None = 2000,
    n_pcs: int = 40,
    n_neighbors: int = 30,
    min_dist: float = 0.2,
    spread: float = 1.2,
) -> np.ndarray:
    X = np.asarray(vectors, dtype=np.float32)
    if top_k_genes is not None:
        mask = gene_mask_by_response_variance(X, top_k_genes)
        X = X[:, mask]
    return run_umap(
        X,
        n_pcs=n_pcs,
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        spread=spread,
        seed=seed,
    )


def load_line_mutations(tahoe: sc.AnnData) -> pd.DataFrame:
    names = list(tahoe.uns["mutation_feature_names"])
    mut = pd.DataFrame(np.asarray(tahoe.obsm["mutation_features"]), columns=names)
    mut["cell_name"] = tahoe.obs["cell_name"].astype(str).values
    return mut.drop_duplicates("cell_name").set_index("cell_name")


def mutation_context(row: pd.Series) -> str:
    kras = bool(row.get("KRAS", 0))
    stk11 = bool(row.get("STK11", 0))
    tp53 = bool(row.get("TP53", 0))
    if kras and stk11 and tp53:
        return "KRAS/STK11/TP53"
    if kras and stk11:
        return "KRAS/STK11"
    if kras and tp53:
        return "KRAS/TP53"
    if kras:
        return "KRAS other"
    return "KRAS WT"


def normalize_tahoe_moa(value: object) -> str:
    text = str(value).strip()
    if text.lower() in {"", "unclear", "unknown", "none", "nan"}:
        return "Unannotated"
    if text not in TAHOE_KEY_MOA:
        return "Other MOA"
    return text


JOINT_MUTATION_UMAP = dict(
    top_k_genes=2000,
    n_pcs=35,
    n_neighbors=45,
    min_dist=0.12,
    spread=0.85,
)

JOINT_MUTATION_COMPACT = dict(inner_scale=0.58, outer_scale=0.32)

TAHOE_MUTATION_UMAP = dict(
    top_k_genes=1500,
    n_pcs=25,
    n_neighbors=80,
    min_dist=0.02,
    spread=0.3,
)


def norm_drug_name(drug: object) -> str:
    return str(drug).lower().strip().split(" (", maxsplit=1)[0]


def harmonized_chemistry_family(row: pd.Series) -> str:
    """Map sci-Plex target family or Tahoe MOA to a shared coarse chemistry bucket."""
    if str(row.get("dataset", "")) == "sci-Plex 3":
        family = str(row.get("target_family", "Other target"))
        return family if family in SCIPLEX_TARGET_COLORS else "Other target"
    moa = str(row.get("raw_moa", row.get("moa", ""))).lower()
    if "hdac" in moa:
        return "HDAC"
    if "jak" in moa or "stat" in moa:
        return "JAK"
    if "aurora" in moa:
        return "Aurora kinase"
    if "mek" in moa or "mapk" in moa:
        return "MEK"
    if any(token in moa for token in ["egfr", "erbb", "tk inhibitor", "multi-tk", "tyrosine kinase"]):
        return "RTK/EGFR"
    if "parp" in moa:
        return "PARP"
    if "mtor" in moa:
        return "MEK"
    if "microtubule" in moa:
        return "Aurora kinase"
    return "Other target"


def sciplex_response_table(
    adata: sc.AnnData,
    min_cells: int,
    *,
    time_hours: float | None = None,
    pool_doses: bool = False,
    compute_umap: bool = True,
) -> tuple[np.ndarray, pd.DataFrame]:
    matrix = lognorm_matrix(adata)
    obs = adata.obs.reset_index(drop=True).copy()
    obs["is_control"] = obs["control"].astype(str).eq("1") | obs["drug"].astype(str).eq("control")
    obs["time_key"] = obs["time"].astype(str)
    ctrl_means = {
        str(time): row_mean(matrix, np.asarray(idx, dtype=int))
        for time, idx in obs.loc[obs["is_control"]].groupby("time_key", observed=True).groups.items()
    }

    vectors: list[np.ndarray] = []
    records: list[dict[str, object]] = []
    non_control = obs.loc[~obs["is_control"]]
    for (drug, dose, time), idx in non_control.groupby(["drug", "dose_value", "time_key"], observed=True).groups.items():
        if time_hours is not None and float(time) != float(time_hours):
            continue
        idx = np.asarray(idx, dtype=int)
        if len(idx) < min_cells or str(time) not in ctrl_means:
            continue
        values = obs.loc[idx]
        moa = str(values["pathway_level_1"].mode(dropna=True).iloc[0])
        target = str(values["target"].mode(dropna=True).iloc[0])
        pathway_level_2 = str(values["pathway_level_2"].mode(dropna=True).iloc[0])
        pathway = str(values["pathway"].mode(dropna=True).iloc[0])
        split = str(values["split"].mode(dropna=True).iloc[0])
        plot_moa = moa if moa in SCIPLEX_KEY_MOA else "Other MOA"
        plot_pathway2 = pathway_level_2 if pathway_level_2 in SCIPLEX_PATHWAY2 else "Other pathway"
        family = target_family(target)
        vectors.append(row_mean(matrix, idx) - ctrl_means[str(time)])
        records.append(
            {
                "dataset": "sci-Plex 3",
                "cell_line": "A549",
                "drug": str(drug),
                "dose_value": float(dose),
                "time": str(time),
                "moa": plot_moa,
                "raw_moa": moa,
                "target": target,
                "target_family": family,
                "pathway_level_2": pathway_level_2,
                "plot_pathway_level_2": plot_pathway2,
                "pathway": pathway,
                "split": split,
                "n_cells": len(idx),
                "mutation_context": "KRAS/STK11",
                "mutation_burden": 5,
            }
        )
    meta = pd.DataFrame.from_records(records)
    if meta.empty:
        return np.empty((0, adata.n_vars), dtype=np.float32), meta
    vectors_array = np.vstack(vectors)
    if pool_doses:
        pooled_vectors: list[np.ndarray] = []
        pooled_records: list[dict[str, object]] = []
        for drug, positions in meta.groupby("drug", observed=True).groups.items():
            idx = np.asarray(list(positions), dtype=int)
            pooled_vectors.append(vectors_array[idx].mean(axis=0))
            row = meta.iloc[idx[0]].to_dict()
            row["n_cells"] = int(meta.iloc[idx]["n_cells"].sum())
            row["n_dose_levels"] = len(idx)
            pooled_records.append(row)
        vectors_array = np.vstack(pooled_vectors)
        meta = pd.DataFrame.from_records(pooled_records)
    meta["response_rms"] = np.sqrt(np.mean(np.square(vectors_array), axis=1))
    if compute_umap:
        meta["umap1"], meta["umap2"] = response_umap(
            vectors_array,
            top_k_genes=2000,
            n_pcs=40,
            n_neighbors=30,
            min_dist=0.2,
            spread=1.2,
        ).T
    return vectors_array, meta


def add_program_scores(meta: pd.DataFrame, vectors: np.ndarray, var_names: pd.Index) -> dict[str, list[str]]:
    gene_to_idx = {str(gene).upper(): i for i, gene in enumerate(var_names)}
    hits_by_program: dict[str, list[str]] = {}
    for program, genes in PROGRAM_GENESETS.items():
        hits = [gene for gene in genes if gene.upper() in gene_to_idx]
        hits_by_program[program] = hits
        if hits:
            idx = [gene_to_idx[gene.upper()] for gene in hits]
            meta[f"program_{program}"] = vectors[:, idx].mean(axis=1)
        else:
            meta[f"program_{program}"] = np.nan
    return hits_by_program


def tahoe_response_table(
    adata: sc.AnnData,
    line_mut: pd.DataFrame,
    min_cells: int,
    *,
    lines: set[str] | None = None,
    compute_umap: bool = True,
) -> tuple[np.ndarray, pd.DataFrame]:
    matrix = lognorm_matrix(adata)
    obs = adata.obs.reset_index(drop=True).copy()
    obs["drug_key"] = obs["drug"].astype(str)
    obs["cell_key"] = obs["cell_name"].astype(str)
    obs["dose_float"] = obs["dose_value"].astype(float)
    obs["is_control"] = obs["drug_key"].eq("DMSO_TF") | obs["dose_float"].eq(0.0)
    ctrl_means = {
        str(line): row_mean(matrix, np.asarray(idx, dtype=int))
        for line, idx in obs.loc[obs["is_control"]].groupby("cell_key", observed=True).groups.items()
    }

    vectors: list[np.ndarray] = []
    records: list[dict[str, object]] = []
    non_control = obs.loc[~obs["is_control"]]
    if lines is not None:
        non_control = non_control.loc[non_control["cell_key"].isin(lines)]
    for (line, drug), idx in non_control.groupby(["cell_key", "drug_key"], observed=True).groups.items():
        idx = np.asarray(idx, dtype=int)
        if len(idx) < min_cells or str(line) not in ctrl_means or str(line) not in line_mut.index:
            continue
        values = obs.loc[idx]
        raw_moa = values["moa-fine"].astype("string").dropna().mode()
        raw_moa_value = "" if raw_moa.empty else raw_moa.iloc[0]
        mut = line_mut.loc[str(line)]
        vectors.append(row_mean(matrix, idx) - ctrl_means[str(line)])
        records.append(
            {
                "dataset": "Tahoe-100M",
                "cell_line": str(line),
                "drug": str(drug),
                "moa": normalize_tahoe_moa(raw_moa_value),
                "raw_moa": str(raw_moa_value),
                "n_cells": len(idx),
                "mutation_context": mutation_context(mut),
                "mutation_burden": int(mut.sum()),
            }
        )
    meta = pd.DataFrame.from_records(records)
    if meta.empty:
        return np.empty((0, adata.n_vars), dtype=np.float32), meta
    vectors_arr = np.vstack(vectors)
    meta["response_rms"] = np.sqrt(np.mean(np.square(vectors_arr), axis=1))
    if compute_umap:
        meta["umap1"], meta["umap2"] = response_umap(vectors_arr, **TAHOE_MUTATION_UMAP).T
    return vectors_arr, meta


def joint_mutation_response_table(
    sciplex: sc.AnnData,
    tahoe: sc.AnnData,
    line_mut: pd.DataFrame,
    *,
    min_cells_sciplex: int,
    min_cells_tahoe: int,
) -> tuple[np.ndarray, pd.DataFrame, int]:
    """Align sci-Plex 24h + all Tahoe lines; one compact joint UMAP (mutation-context view)."""
    sp_vectors, sp_meta = sciplex_response_table(
        sciplex,
        min_cells_sciplex,
        time_hours=24.0,
        pool_doses=True,
        compute_umap=False,
    )
    th_vectors, th_meta = tahoe_response_table(
        tahoe,
        line_mut,
        min_cells_tahoe,
        lines=None,
        compute_umap=False,
    )
    if sp_meta.empty or th_meta.empty:
        raise RuntimeError("Joint mutation response table is empty; check filters and min_cells.")

    sp_idx, th_idx, gene_labels = shared_gene_column_map(sciplex.var, tahoe.var)
    if len(gene_labels) < 100:
        raise RuntimeError(f"Only {len(gene_labels)} shared genes; need a larger overlap for joint UMAP.")

    combined = np.vstack([sp_vectors[:, sp_idx], th_vectors[:, th_idx]])
    meta = pd.concat([sp_meta, th_meta], ignore_index=True)
    meta["line_label"] = np.where(
        meta["dataset"].eq("sci-Plex 3"),
        "A549 (sci-Plex)",
        meta["cell_line"].astype(str),
    )
    meta["n_shared_genes"] = len(gene_labels)
    meta["response_rms"] = np.sqrt(np.mean(np.square(combined), axis=1))
    umap_xy = response_umap(combined, **JOINT_MUTATION_UMAP)
    umap_xy = compact_line_umap_coords(
        umap_xy,
        meta["line_label"].to_numpy(),
        **JOINT_MUTATION_COMPACT,
    )
    meta["umap1"], meta["umap2"] = umap_xy.T
    return combined, meta, len(gene_labels)


def line_center_response_vectors(vectors: np.ndarray, meta: pd.DataFrame) -> tuple[np.ndarray, pd.DataFrame]:
    """Line-center responses; fit UMAP on annotated KEY_MOA only; project background."""
    centered = vectors.copy()
    for line, idx in meta.groupby("cell_line", observed=True).groups.items():
        positions = np.asarray(idx, dtype=int)
        centered[positions] -= vectors[positions].mean(axis=0, keepdims=True)

    annotated_mask = meta["moa"].isin(TAHOE_KEY_MOA).to_numpy()
    background_mask = ~annotated_mask
    # Gene filter from annotated conditions only
    gene_mask = gene_mask_by_response_variance(centered[annotated_mask], 1500)
    X_ann = centered[annotated_mask][:, gene_mask]
    X_bg = centered[background_mask][:, gene_mask] if background_mask.any() else None

    umap_ann, umap_bg = run_umap_fit_project(
        X_ann,
        X_bg,
        n_pcs=40,
        n_neighbors=20,
        min_dist=0.15,
        spread=1.0,
        seed=0,
    )

    centered_meta = meta.copy()
    coords = np.zeros((len(meta), 2), dtype=float)
    coords[annotated_mask] = umap_ann
    if umap_bg is not None:
        coords[background_mask] = umap_bg
    centered_meta["umap1"] = coords[:, 0]
    centered_meta["umap2"] = coords[:, 1]
    centered_meta["is_annotated_moa"] = annotated_mask
    return centered, centered_meta


def scatter_categories(
    ax: plt.Axes,
    meta: pd.DataFrame,
    column: str,
    order: list[str],
    colors: dict[str, str],
    background_labels: set[str] | None = None,
    size: float = 9,
    format_labels: bool = True,
) -> None:
    background_labels = background_labels or set()
    for label in order:
        mask = meta[column].eq(label).to_numpy()
        if not np.any(mask):
            continue
        ax.scatter(
            meta.loc[mask, "umap1"],
            meta.loc[mask, "umap2"],
            s=size if label not in background_labels else max(5, size - 2),
            color=colors[label],
            alpha=0.24 if label in background_labels else 0.78,
            linewidth=0,
            label=format_moa_label(label) if format_labels else label,
            rasterized=True,
        )


def finish_umap_axis(ax: plt.Axes, title: str) -> None:
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title(title, pad=5)


def plot_joint_mutation_response(meta: pd.DataFrame, n_shared_genes: int) -> plt.Figure:
    """Joint response UMAP: all Tahoe lines + sci-Plex 24h, mutation-context palette."""
    set_cell_style(font_size=EXPLORATION_FONT_PT)
    fig, ax = plt.subplots(figsize=nature_figsize("double", height_mm=78))
    rms = meta["response_rms"].to_numpy(dtype=float)
    sizes = np.clip(6 + 22 * (rms / (np.nanpercentile(rms, 95) + 1e-9)), 6, 28)

    order = [label for label in MUTATION_CONTEXT_COLORS if label in set(meta["mutation_context"])]
    for label in order:
        for dataset, marker, edge, show_label in (
            ("Tahoe-100M", "o", "none", True),
            ("sci-Plex 3", "o", "#111111", False),
        ):
            mask = meta["mutation_context"].eq(label) & meta["dataset"].eq(dataset)
            if not mask.any():
                continue
            sub = meta.loc[mask]
            sub_sizes = sizes[mask.to_numpy()]
            ax.scatter(
                sub["umap1"],
                sub["umap2"],
                s=sub_sizes + (3 if dataset == "sci-Plex 3" else 0),
                marker=marker,
                color=MUTATION_CONTEXT_COLORS[label],
                alpha=0.7 if dataset == "sci-Plex 3" else 0.6,
                linewidths=0.8 if edge != "none" else 0,
                edgecolors=edge,
                label=label if show_label else None,
                rasterized=True,
                zorder=3 if dataset == "sci-Plex 3" else 2,
            )

    line_labels = sorted(meta["line_label"].unique())
    cents = []
    for line in line_labels:
        sub = meta.loc[meta["line_label"].eq(line)]
        cents.append([sub["umap1"].mean(), sub["umap2"].mean()])
    label_centroids(
        ax,
        np.asarray(cents),
        line_labels,
        fontsize=EXPLORATION_ANNOTATION_PT,
        offset_scale=0.07,
        leader=True,
        halo=False,
    )

    # Frame the full point range (not just the 5-95% quantiles) with generous
    # padding so edge lines like A-427 (bottom) and SHP-77 (right) and their
    # leader-line labels stay inside the axes instead of being clipped.
    x = meta["umap1"].to_numpy(dtype=float)
    y = meta["umap2"].to_numpy(dtype=float)
    x_span = float(x.max() - x.min()) or 1.0
    y_span = float(y.max() - y.min()) or 1.0
    ax.set_xlim(x.min() - x_span * 0.12, x.max() + x_span * 0.12)
    ax.set_ylim(y.min() - y_span * 0.12, y.max() + y_span * 0.12)
    # No equal-aspect lock: UMAP axes are unitless, and forcing equal scale with
    # the far sci-Plex/NCI-H596 outlier cluster squishes the panel. Filling the
    # frame keeps all lines and their labels legible.

    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title("Joint Response UMAP — Tahoe + sci-Plex 24h", pad=4, fontsize=EXPLORATION_FONT_PT)
    ax.tick_params(axis="both", which="major", length=3.0, width=0.7, direction="out", labelsize=EXPLORATION_FONT_PT)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    n_sp = int((meta["dataset"] == "sci-Plex 3").sum())
    n_th = int((meta["dataset"] == "Tahoe-100M").sum())
    ax.legend(
        frameon=False,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        markerscale=1.8,
        fontsize=EXPLORATION_FONT_PT,
        title="Mutation context",
        title_fontsize=EXPLORATION_FONT_PT,
    )
    fig.subplots_adjust(left=0.08, right=0.78, bottom=0.16, top=0.90)
    # Footnote below the axes keeps it off the low-lying HOP62 / A-427 labels.
    fig.text(
        0.43,
        0.03,
        (
            f"DMSO-/control-subtracted; not line-centered; {n_shared_genes:,} shared genes; "
            f"sci-Plex 24h n={n_sp}, Tahoe n={n_th}; black ring = sci-Plex A549"
        ),
        ha="center",
        va="bottom",
        fontsize=EXPLORATION_ANNOTATION_PT,
        color="0.20",
    )
    return fig


def plot_sciplex_dose_time(meta: pd.DataFrame) -> plt.Figure:
    """Two-panel E3a: full dose×time embedding + 24 h-only dose gradient."""
    set_cell_style(font_size=7)
    fig, axes = plt.subplots(1, 2, figsize=cell_figsize("full", height_mm=95), sharex=False, sharey=False)
    marker_by_time = {"24.0": "o", "72.0": "^"}
    dose = np.log10(meta["dose_value"].astype(float).to_numpy())
    # Draw low dose first so high dose sits on top
    order_idx = np.argsort(dose)

    def _scatter_panel(ax: plt.Axes, mask: np.ndarray, with_shapes: bool) -> None:
        idx = order_idx[mask[order_idx]]
        for i in idx:
            time = str(meta.iloc[i]["time"])
            marker = marker_by_time.get(time, "o") if with_shapes else "o"
            ax.scatter(
                meta.iloc[i]["umap1"],
                meta.iloc[i]["umap2"],
                c=[dose[i]],
                cmap="viridis",
                vmin=1,
                vmax=4,
                marker=marker,
                s=8,
                alpha=0.55,
                linewidth=0,
                rasterized=True,
            )

    # Faster vectorized scatter: sort then plot by time layers
    def _scatter_sorted(ax: plt.Axes, sub: pd.DataFrame, with_shapes: bool) -> None:
        sub = sub.assign(dose_log=np.log10(sub["dose_value"].astype(float))).sort_values("dose_log")
        for time, marker in (marker_by_time.items() if with_shapes else [("all", "o")]):
            if with_shapes:
                part = sub.loc[sub["time"].astype(str).eq(time)]
            else:
                part = sub
            if part.empty:
                continue
            ax.scatter(
                part["umap1"],
                part["umap2"],
                c=part["dose_log"],
                cmap="viridis",
                vmin=1,
                vmax=4,
                marker=marker if with_shapes else "o",
                s=8,
                alpha=0.55,
                linewidth=0,
                rasterized=True,
            )

    _scatter_sorted(axes[0], meta, with_shapes=True)
    meta24 = meta.loc[meta["time"].astype(str).eq("24.0")]
    _scatter_sorted(axes[1], meta24, with_shapes=False)

    label_targets = ["HDAC", "JAK", "Aurora Kinase", "MEK"]
    for ax, df in zip(axes, [meta, meta24]):
        cents = []
        labs = []
        for target in label_targets:
            sub = df.loc[df["target"].eq(target)]
            if len(sub) < 3:
                continue
            cents.append([sub["umap1"].median(), sub["umap2"].median()])
            labs.append(target.replace("Aurora Kinase", "Aurora"))
        if cents:
            label_centroids(ax, np.asarray(cents), labs, fontsize=5.0, offset_scale=0.06, leader=True)

    finish_umap_axis(axes[0], "All times (dose × time)")
    finish_umap_axis(axes[1], "24 h only (dose gradient)")
    fig.suptitle("sci-Plex 3 A549 Response UMAP — chemistry on fixed genotype", y=0.98, fontsize=8)
    cb = fig.colorbar(
        plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(vmin=1, vmax=4)),
        ax=axes,
        fraction=0.03,
        pad=0.02,
    )
    cb.set_ticks([1, 2, 3, 4])
    cb.set_ticklabels(["10", "100", "1,000", "10,000"])
    cb.set_label("Dose (nM)")
    time_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="0.25", markeredgecolor="none", markersize=5, label="24 h"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor="0.25", markeredgecolor="none", markersize=5, label="72 h"),
    ]
    axes[0].legend(handles=time_handles, frameon=False, loc="upper left", fontsize=5.5, title="Time")
    fig.subplots_adjust(left=0.06, right=0.88, bottom=0.10, top=0.88, wspace=0.12)
    return fig


def plot_sciplex_target(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    order = ["Other target", *[label for label in SCIPLEX_TARGET_FAMILIES if label in set(meta["target_family"])]]
    scatter_categories(
        ax,
        meta,
        "target_family",
        order,
        SCIPLEX_TARGET_COLORS,
        background_labels={"Other target"},
        size=10,
        format_labels=False,
    )
    finish_umap_axis(ax, "sci-Plex 3 A549 Response UMAP by Target Family")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=1.8, fontsize=5.6)
    fig.subplots_adjust(left=0.10, right=0.72, bottom=0.12, top=0.90)
    return fig


def plot_sciplex_strength(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    vmax = float(np.nanpercentile(meta["response_rms"], 98))
    sca = ax.scatter(
        meta["umap1"],
        meta["umap2"],
        c=meta["response_rms"],
        cmap="magma",
        vmin=0,
        vmax=vmax,
        s=11,
        alpha=0.84,
        linewidth=0,
        rasterized=True,
    )
    finish_umap_axis(ax, "sci-Plex 3 A549 Response UMAP by Response Strength")
    cb = fig.colorbar(sca, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("RMS response vector")
    fig.subplots_adjust(left=0.10, right=0.83, bottom=0.12, top=0.90)
    return fig


def plot_sciplex_time_facet(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, axes = plt.subplots(1, 2, figsize=cell_figsize("full", height_mm=82), sharex=True, sharey=True)
    dose = np.log10(meta["dose_value"].astype(float).to_numpy())
    sca = None
    for i, (ax, time) in enumerate(zip(axes, ["24.0", "72.0"])):
        mask = meta["time"].astype(str).eq(time).to_numpy()
        sca = ax.scatter(
            meta.loc[mask, "umap1"],
            meta.loc[mask, "umap2"],
            c=dose[mask],
            cmap="viridis",
            vmin=1,
            vmax=4,
            s=10,
            alpha=0.82,
            linewidth=0,
            rasterized=True,
        )
        finish_umap_axis(ax, f"{time.replace('.0', '')} h")
        if i > 0:
            ax.set_ylabel("")
    if sca is not None:
        cb = fig.colorbar(sca, ax=axes, fraction=0.035, pad=0.02)
        cb.set_ticks([1, 2, 3, 4])
        cb.set_ticklabels(["10", "100", "1,000", "10,000"])
        cb.set_label("Dose (nM)")
    fig.suptitle("sci-Plex 3 A549 Response UMAP by Time and Dose", y=0.98)
    fig.subplots_adjust(left=0.08, right=0.86, bottom=0.14, top=0.86, wspace=0.05)
    return fig


def select_trajectory_drugs(meta: pd.DataFrame) -> dict[str, str]:
    selected: dict[str, str] = {}
    for family in ["HDAC", "JAK", "Aurora kinase", "PARP", "HIF", "MEK"]:
        subset = meta.loc[meta["target_family"].eq(family)]
        if subset.empty:
            continue
        counts = subset.groupby("drug", observed=True).size()
        eligible = counts[counts >= 4].index
        subset = subset.loc[subset["drug"].isin(eligible)]
        if subset.empty:
            continue
        selected[family] = subset.groupby("drug", observed=True)["response_rms"].median().idxmax()
    return selected


def plot_sciplex_dose_trajectory(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    ax.scatter(meta["umap1"], meta["umap2"], s=7, color="#E6E6E6", alpha=0.55, linewidth=0, rasterized=True)
    selected = select_trajectory_drugs(meta)
    line_styles = {"24.0": "-", "72.0": "--"}
    markers = {"24.0": "o", "72.0": "^"}
    handles: list[Line2D] = []
    for family, drug in selected.items():
        color = SCIPLEX_TARGET_COLORS[family]
        handles.append(Line2D([0], [0], color=color, marker="o", markersize=4, lw=1.2, label=family))
        for time, group in meta.loc[meta["drug"].eq(drug)].groupby("time", observed=True):
            group = group.sort_values("dose_value")
            if len(group) < 2:
                continue
            ax.plot(
                group["umap1"],
                group["umap2"],
                color=color,
                lw=1.1,
                ls=line_styles.get(str(time), "-"),
                alpha=0.85,
                zorder=3,
            )
            ax.scatter(
                group["umap1"],
                group["umap2"],
                s=18,
                marker=markers.get(str(time), "o"),
                color=color,
                edgecolor="white",
                linewidth=0.3,
                zorder=4,
            )
            end = group.iloc[-1]
            ax.text(
                end["umap1"],
                end["umap2"],
                short_drug_label(drug, 18),
                fontsize=4.8,
                color="black",
                path_effects=[pe.withStroke(linewidth=1.6, foreground="white")],
            )
    finish_umap_axis(ax, "sci-Plex 3 A549 Selected Dose-Response Trajectories")
    time_handles = [
        Line2D([0], [0], color="0.25", marker="o", markersize=4, lw=1.0, ls="-", label="24 h"),
        Line2D([0], [0], color="0.25", marker="^", markersize=4, lw=1.0, ls="--", label="72 h"),
    ]
    legend1 = ax.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(0.02, 0.98), fontsize=5.3, title="Selected target")
    ax.add_artist(legend1)
    ax.legend(handles=time_handles, frameon=False, loc="upper left", bbox_to_anchor=(0.02, 0.56), fontsize=5.5, title="Exposure")
    ax.text(
        0.01,
        0.02,
        "Lines connect 10 -> 10,000 nM for selected high-response drugs",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=6,
        color="0.20",
    )
    fig.subplots_adjust(left=0.10, right=0.95, bottom=0.12, top=0.90)
    return fig


def plot_sciplex_split(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    order = [split for split in ["train", "valid", "ood"] if split in set(meta["split"])]
    scatter_categories(ax, meta, "split", order, SPLIT_COLORS, size=10, format_labels=False)
    finish_umap_axis(ax, "sci-Plex 3 A549 Response UMAP by Modeling Split")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=1.8, fontsize=6)
    fig.subplots_adjust(left=0.10, right=0.80, bottom=0.12, top=0.90)
    return fig


def plot_sciplex_pathway2(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    order = ["Other pathway", *[label for label in SCIPLEX_PATHWAY2 if label in set(meta["plot_pathway_level_2"])]]
    scatter_categories(
        ax,
        meta,
        "plot_pathway_level_2",
        order,
        SCIPLEX_PATHWAY2_COLORS,
        background_labels={"Other pathway"},
        size=10,
    )
    finish_umap_axis(ax, "sci-Plex 3 A549 Response UMAP by Fine Pathway")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=1.8, fontsize=5.3)
    fig.subplots_adjust(left=0.10, right=0.70, bottom=0.12, top=0.90)
    return fig


def plot_sciplex_program_scores(meta: pd.DataFrame, hits_by_program: dict[str, list[str]]) -> plt.Figure:
    set_cell_style(font_size=6.5)
    fig, axes = plt.subplots(2, 3, figsize=cell_figsize("full", height_mm=130), sharex=True, sharey=True)
    programs = list(PROGRAM_GENESETS)
    all_values = np.concatenate([meta[f"program_{program}"].dropna().to_numpy() for program in programs])
    vmax = float(np.nanpercentile(np.abs(all_values), 98)) if len(all_values) else 1.0
    norm = mcolors.TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    sca = None
    for i, (ax, program) in enumerate(zip(axes.ravel(), programs)):
        values = meta[f"program_{program}"]
        sca = ax.scatter(
            meta["umap1"],
            meta["umap2"],
            c=values,
            cmap="coolwarm",
            norm=norm,
            s=7,
            alpha=0.82,
            linewidth=0,
            rasterized=True,
        )
        finish_umap_axis(ax, f"{program} (n={len(hits_by_program.get(program, []))})")
        row, col = divmod(i, 3)
        if row == 0:
            ax.set_xlabel("")
        if col > 0:
            ax.set_ylabel("")
    if sca is not None:
        cb = fig.colorbar(sca, ax=axes, fraction=0.035, pad=0.02)
        cb.set_label("Mean response over signature genes")
    fig.suptitle("sci-Plex 3 A549 Response UMAP by Biological Program Score", y=0.99)
    fig.subplots_adjust(left=0.08, right=0.86, bottom=0.08, top=0.90, wspace=0.08, hspace=0.20)
    return fig


def plot_sciplex(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    order = ["Other MOA", *[label for label in SCIPLEX_KEY_MOA if label in set(meta["moa"])]]
    scatter_categories(ax, meta, "moa", order, SCIPLEX_MOA_COLORS, background_labels={"Other MOA"}, size=10)
    finish_umap_axis(ax, "sci-Plex 3 A549 Response UMAP by Drug MOA")
    ax.text(
        0.01,
        0.02,
        "A549 driver context: KRAS, STK11, CDKN2A, CDKN2B, SMARCA4",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=6,
        color="0.20",
    )
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=1.8, fontsize=6)
    fig.subplots_adjust(left=0.10, right=0.74, bottom=0.12, top=0.90)
    return fig


def plot_tahoe_moa(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    order = [
        "Unannotated",
        "Other MOA",
        *[label for label in TAHOE_KEY_MOA if label in set(meta["moa"])],
    ]
    scatter_categories(ax, meta, "moa", order, TAHOE_MOA_COLORS, background_labels={"Unannotated", "Other MOA"}, size=9)
    finish_umap_axis(ax, "Tahoe-100M Response UMAP by Drug MOA")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=1.8, fontsize=5.5)
    fig.subplots_adjust(left=0.10, right=0.72, bottom=0.12, top=0.90)
    return fig


def plot_tahoe_line_centered_moa(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    # Background first
    if "is_annotated_moa" in meta.columns:
        bg = meta.loc[~meta["is_annotated_moa"]]
        fg = meta.loc[meta["is_annotated_moa"]]
    else:
        bg = meta.loc[~meta["moa"].isin(TAHOE_KEY_MOA)]
        fg = meta.loc[meta["moa"].isin(TAHOE_KEY_MOA)]
    if len(bg):
        ax.scatter(
            bg["umap1"],
            bg["umap2"],
            s=5,
            color="#E8E8E8",
            alpha=0.25,
            linewidth=0,
            label="Unannotated / other",
            rasterized=True,
            zorder=1,
        )
    # Foreground KEY_MOA with n≥3
    counts = fg["moa"].value_counts()
    order = [m for m in TAHOE_KEY_MOA if counts.get(m, 0) >= 3]
    for label in order:
        part = fg.loc[fg["moa"].eq(label)]
        ax.scatter(
            part["umap1"],
            part["umap2"],
            s=14,
            color=TAHOE_MOA_COLORS[label],
            alpha=0.82,
            linewidth=0,
            label=format_moa_label(label),
            rasterized=True,
            zorder=2,
        )
    finish_umap_axis(ax, "Tahoe-100M Line-Centered Response UMAP by Drug MOA")
    ax.text(
        0.01,
        0.02,
        "UMAP fit on annotated MOA only; line mean subtracted; Unannotated projected as background",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.5,
        color="0.20",
    )
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=1.4, fontsize=5.5)
    fig.subplots_adjust(left=0.10, right=0.72, bottom=0.12, top=0.90)
    return fig


def plot_tahoe_mutation(meta: pd.DataFrame) -> plt.Figure:
    set_cell_style(font_size=7)
    fig, ax = plt.subplots(figsize=cell_figsize("full", height_mm=105))
    # Point size by response strength
    rms = meta["response_rms"].to_numpy(dtype=float) if "response_rms" in meta.columns else np.ones(len(meta))
    sizes = np.clip(4 + 18 * (rms / (np.nanpercentile(rms, 95) + 1e-9)), 4, 22)
    order = [label for label in MUTATION_CONTEXT_COLORS if label in set(meta["mutation_context"])]
    for label in order:
        mask = meta["mutation_context"].eq(label).to_numpy()
        ax.scatter(
            meta.loc[mask, "umap1"],
            meta.loc[mask, "umap2"],
            s=sizes[mask],
            color=MUTATION_CONTEXT_COLORS[label],
            alpha=0.65,
            linewidth=0,
            label=label,
            rasterized=True,
        )
    lines = sorted(meta["cell_line"].unique())
    cents = []
    for line in lines:
        sub = meta.loc[meta["cell_line"].eq(line)]
        cents.append([sub["umap1"].mean(), sub["umap2"].mean()])
    label_centroids(ax, np.asarray(cents), lines, fontsize=5.0, offset_scale=0.07, leader=True)
    finish_umap_axis(ax, "Tahoe-100M Response UMAP by Mutation Context")
    ax.text(
        0.01,
        0.02,
        "DMSO-subtracted; not line-centered — genotype still dominates response space",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.5,
        color="0.20",
    )
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=1.8, fontsize=6)
    fig.subplots_adjust(left=0.10, right=0.76, bottom=0.12, top=0.90)
    return fig


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    print("loading Tahoe mutation metadata...", flush=True)
    tahoe_for_mut = sc.read_h5ad(args.tahoe)
    line_mut = load_line_mutations(tahoe_for_mut)

    print("building joint mutation response vectors...", flush=True)
    sciplex = sc.read_h5ad(args.sciplex)
    _, joint_meta, n_shared_genes = joint_mutation_response_table(
        sciplex,
        tahoe_for_mut,
        line_mut,
        min_cells_sciplex=args.min_cells_sciplex,
        min_cells_tahoe=args.min_cells_tahoe,
    )
    print(
        f"joint response points: {len(joint_meta)} "
        f"(sci-Plex {int((joint_meta['dataset'] == 'sci-Plex 3').sum())}, "
        f"Tahoe {int((joint_meta['dataset'] == 'Tahoe-100M').sum())}); "
        f"shared genes: {n_shared_genes}",
        flush=True,
    )

    figures = [
        (plot_joint_mutation_response(joint_meta, n_shared_genes), args.stem_joint_mutation),
    ]
    if args.include_supporting:
        tahoe_vectors, tahoe_meta = tahoe_response_table(tahoe_for_mut, line_mut, min_cells=args.min_cells_tahoe)
        print(f"Tahoe response points: {len(tahoe_meta)}", flush=True)
        sciplex_vectors, sciplex_meta = sciplex_response_table(sciplex, min_cells=args.min_cells_sciplex)
        print(f"sci-Plex response points: {len(sciplex_meta)}", flush=True)
        hits_by_program = add_program_scores(sciplex_meta, sciplex_vectors, sciplex.var_names)
        _, tahoe_line_centered_meta = line_center_response_vectors(tahoe_vectors, tahoe_meta)
        figures.extend(
            [
                (plot_tahoe_mutation(tahoe_meta), args.stem_tahoe_mutation),
                (plot_sciplex_dose_time(sciplex_meta), args.stem_sciplex_dose),
                (plot_sciplex_target(sciplex_meta), args.stem_sciplex_target),
                (plot_sciplex_strength(sciplex_meta), args.stem_sciplex_strength),
                (plot_sciplex_dose_trajectory(sciplex_meta), args.stem_sciplex_trajectory),
                (plot_sciplex_time_facet(sciplex_meta), args.stem_sciplex_time_facet),
                (plot_sciplex_split(sciplex_meta), args.stem_sciplex_split),
                (plot_sciplex_pathway2(sciplex_meta), args.stem_sciplex_pathway2),
                (plot_sciplex_program_scores(sciplex_meta, hits_by_program), args.stem_sciplex_programs),
                (plot_sciplex(sciplex_meta), args.stem_sciplex),
                (plot_tahoe_moa(tahoe_meta), args.stem_tahoe_moa),
                (plot_tahoe_line_centered_moa(tahoe_line_centered_meta), args.stem_tahoe_line_centered),
            ]
        )
    for fig, stem in figures:
        paths = save_cell_figure(fig, stem, outdir=args.outdir)
        plt.close(fig)
        for path in paths:
            print(f"wrote {path}")


if __name__ == "__main__":
    main()
