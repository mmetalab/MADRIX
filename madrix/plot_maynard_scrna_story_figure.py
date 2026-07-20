#!/usr/bin/env python3
"""Build a Cell-style Maynard scRNA-seq story figure.

Panels cover the annotated tissue UMAP, marker genes, model performance, and
driver/state-specific drug predictions.
"""

from __future__ import annotations

import argparse
import gc
import pathlib
import re
from collections import OrderedDict

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_RAW = ROOT / "datasets" / "tissue_maynard" / "maynard2020_3ca_raw.h5ad"
DEFAULT_V2 = ROOT / "datasets" / "tissue_maynard" / "maynard2020_cpa_ready_v2.h5ad"
DEFAULT_RESULT = ROOT / "madrix" / "results" / "tissue_maynard_v2"
from figure_registry import MAIN_DIR as DEFAULT_OUTDIR

CANONICAL_MARKERS: OrderedDict[str, list[str]] = OrderedDict(
    [
        ("Malignant/Epithelial", ["EPCAM", "KRT18", "SFTPA1"]),
        ("T/NK", ["CD3D", "NKG7"]),
        ("B/Plasma", ["MS4A1", "JCHAIN"]),
        ("Macrophage/DC", ["LYZ", "C1QA"]),
        ("Fibroblast", ["COL1A1", "DCN"]),
        ("Endothelial", ["PECAM1", "VWF"]),
        ("Mast", ["TPSAB1", "CPA3"]),
    ]
)

MALIGNANT_PROGRAMS: OrderedDict[str, list[str]] = OrderedDict(
    [
        ("Alveolar", ["SFTPA1", "SFTPA2", "SFTPB", "NAPSA", "SLC34A2"]),
        ("IFN/MHC", ["ISG15", "IFI6", "IFITM1", "HLA-DRA", "HLA-DPA1", "HLA-DPB1"]),
        ("EMT", ["VIM", "FN1", "COL1A1", "COL1A2", "TAGLN"]),
        ("Cell cycle", ["MKI67", "TOP2A", "PCNA", "TYMS", "MCM6"]),
        ("Stress", ["JUN", "FOS", "HSPA1A", "DDIT3", "ATF3"]),
        ("Secreted", ["MUC1", "MUC5B", "AGR2", "CEACAM5"]),
    ]
)

CLINICAL_DRUG_PATTERNS = [
    "Osimertinib",
    "Erlotinib",
    "Gefitinib",
    "Afatinib",
    "Almonertinib",
    "Crizotinib",
    "Alectinib",
    "Ceritinib",
    "Lorlatinib",
    "Dabrafenib",
    "Trametinib",
    "Sotorasib",
    "Adagrasib",
]

COLOR_POOL = [
    OKABE_ITO["blue"],
    OKABE_ITO["orange"],
    OKABE_ITO["green"],
    OKABE_ITO["reddish_purple"],
    OKABE_ITO["sky_blue"],
    OKABE_ITO["vermillion"],
    "#7F7F7F",
    "#9467BD",
    "#8C564B",
    "#17BECF",
    "#BCBD22",
    "#E377C2",
    "#1F77B4",
    "#FF7F0E",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot Maynard scRNA-seq UMAP/marker/performance story figure.")
    p.add_argument("--raw", type=pathlib.Path, default=DEFAULT_RAW)
    p.add_argument("--v2", type=pathlib.Path, default=DEFAULT_V2)
    p.add_argument("--result-dir", type=pathlib.Path, default=DEFAULT_RESULT)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    p.add_argument("--stem", default="sec3a_maynard_cohort")
    p.add_argument("--min-cells", type=int, default=20)
    p.add_argument("--max-cell-types", type=int, default=10)
    p.add_argument("--max-marker-genes", type=int, default=18)
    p.add_argument("--top-deg-per-group", type=int, default=3)
    p.add_argument("--seed", type=int, default=0)
    return p.parse_args()


def short_label(value: object, max_len: int = 22) -> str:
    text = re.sub(r"\s*\([^)]*\)", "", str(value))
    text = text.replace("Interferon/MHC-II", "IFN/MHC")
    text = text.replace("Cell Cycle", "Cycle")
    text = text.replace("Protein maturation", "Protein mat.")
    text = text.replace("t-test_overestim_var", "t-test")
    text = text.replace("_", " ")
    text = re.sub(r"\s+", " ", text).strip()
    return text if len(text) <= max_len else text[: max_len - 1] + "."


def drug_label(value: object, max_len: int = 22) -> str:
    text = re.sub(r"\s*\([^)]*\)", "", str(value))
    text = re.sub(
        r"\b(ditosylate|disodium hexahydrate|dimesylate|hydrochloride|sulfate|mesylate|maleate|citrate|solvate)\b",
        "",
        text,
        flags=re.IGNORECASE,
    )
    text = re.sub(r"\s+", " ", text).strip()
    return text if len(text) <= max_len else text[: max_len - 1] + "."


def split_label(value: object, max_len: int = 16) -> str:
    text = short_label(value, max_len * 2)
    if len(text) <= max_len:
        return text
    parts = text.split(" ")
    if len(parts) <= 1:
        return text[: max_len - 1] + "."
    midpoint = len(parts) // 2
    return " ".join(parts[:midpoint]) + "\n" + " ".join(parts[midpoint:])


def read_csv(path: pathlib.Path) -> pd.DataFrame:
    return pd.read_csv(path) if path.exists() else pd.DataFrame()


def require_columns(df: pd.DataFrame, columns: list[str], label: str) -> None:
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise ValueError(f"{label} missing required columns: {missing}")


def gene_symbol_map(adata: sc.AnnData) -> dict[str, str]:
    if "gene_symbol" not in adata.var:
        return {str(x): str(x) for x in adata.var_names}
    symbols = adata.var["gene_symbol"].astype(str)
    return {symbol: str(var_name) for symbol, var_name in zip(symbols, adata.var_names) if symbol and symbol != "nan"}


def finite_umap_obs(obs: pd.DataFrame) -> pd.DataFrame:
    require_columns(obs, ["umap1", "umap2"], "Maynard V2 obs")
    x = pd.to_numeric(obs["umap1"], errors="coerce")
    y = pd.to_numeric(obs["umap2"], errors="coerce")
    keep = np.isfinite(x.to_numpy()) & np.isfinite(y.to_numpy())
    if keep.sum() == 0:
        raise ValueError("No finite UMAP coordinates found in umap1/umap2.")
    out = obs.loc[keep].copy()
    out["umap1_num"] = x.loc[keep].to_numpy(dtype=float)
    out["umap2_num"] = y.loc[keep].to_numpy(dtype=float)
    return out


def major_categories(series: pd.Series, min_cells: int, max_categories: int, keep_unknown: bool = True) -> pd.Series:
    labels = series.astype(str).fillna("unknown")
    counts = labels.value_counts()
    keep = counts[counts >= min_cells].head(max_categories).index
    if not keep_unknown:
        keep = [x for x in keep if x.lower() not in {"unknown", "nan"}]
    mapped = labels.where(labels.isin(keep), "Other")
    return mapped.astype(str)


def ordered_counts(series: pd.Series, exclude: set[str] | None = None) -> pd.Index:
    exclude = exclude or set()
    counts = series.astype(str).value_counts()
    return pd.Index([x for x in counts.index if x not in exclude])


def category_colors(categories: list[str]) -> dict[str, str]:
    return {cat: COLOR_POOL[i % len(COLOR_POOL)] for i, cat in enumerate(categories)}


def plot_umap(
    ax,
    obs: pd.DataFrame,
    color_col: str,
    title: str,
    max_legend: int = 12,
    point_size: float = 2.4,
) -> None:
    require_columns(obs, ["umap1_num", "umap2_num", color_col], title)
    order = list(ordered_counts(obs[color_col]))
    if "Other" in order:
        order = [x for x in order if x != "Other"] + ["Other"]
    colors = category_colors(order)
    for cat in order:
        sub = obs[obs[color_col].astype(str) == cat]
        ax.scatter(
            sub["umap1_num"],
            sub["umap2_num"],
            s=point_size,
            c=colors[cat],
            label=short_label(cat, 18),
            linewidths=0,
            alpha=0.72 if cat != "Other" else 0.35,
            rasterized=True,
        )
    ax.set_title(title)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.legend(
        frameon=False,
        markerscale=2.1,
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        borderaxespad=0,
        handletextpad=0.15,
        labelspacing=0.18,
        columnspacing=0.6,
        fontsize=5.4,
        ncol=1,
    )


def plot_malignant_patient_umap(ax, obs: pd.DataFrame, patient_col: str) -> None:
    mal = obs[obs["cell_type_clean"].astype(str) == "Malignant"].copy()
    if mal.empty:
        ax.text(0.5, 0.5, "No malignant cells", ha="center", va="center")
        ax.set_axis_off()
        return
    plot_umap(ax, mal, patient_col, "Malignant cells by patient", max_legend=8, point_size=3.0)


def plot_malignant_state_umap(ax, obs: pd.DataFrame) -> None:
    mal = obs[obs["cell_type_clean"].astype(str) == "Malignant"].copy()
    if mal.empty:
        ax.text(0.5, 0.5, "No malignant cells", ha="center", va="center")
        ax.set_axis_off()
        return
    mal["state_plot"] = major_categories(mal["cell_state_clean"], min_cells=10, max_categories=8, keep_unknown=False)
    plot_umap(ax, mal, "state_plot", "Malignant transcriptional states", max_legend=8, point_size=3.0)


def plot_treatment_state_bar(ax, obs: pd.DataFrame) -> pd.Series:
    mal = obs[obs["cell_type_clean"].astype(str) == "Malignant"].copy()
    if mal.empty or "treatment_state" not in mal.columns:
        ax.text(0.5, 0.5, "No treatment-state data", ha="center", va="center")
        ax.set_axis_off()
        return pd.Series(dtype=int)
    counts = mal["treatment_state"].astype(str).value_counts()
    order = [x for x in ["TN", "TX", "RD", "PD", "unknown"] if x in counts.index]
    if not order:
        order = list(counts.index[:6])
    vals = counts.reindex(order).fillna(0).astype(int)
    ax.bar(np.arange(len(vals)), vals.values, color=OKABE_ITO["blue"], width=0.65)
    ax.set_xticks(np.arange(len(vals)))
    ax.set_xticklabels(vals.index, rotation=45, ha="right")
    ax.set_ylabel("Malignant cells")
    ax.set_title("Treatment status")
    return vals


def compute_cell_program_scores(
    raw: sc.AnnData,
    obs: pd.DataFrame,
    mask: pd.Series,
    program_sets: OrderedDict[str, list[str]],
) -> pd.DataFrame:
    symbol_to_var = gene_symbol_map(raw)
    keep = mask.reindex(raw.obs_names, fill_value=False).astype(bool).to_numpy()
    if keep.sum() == 0:
        return pd.DataFrame()
    state_col = "cell_state_clean"
    states = obs.loc[raw.obs_names[keep], state_col].astype(str).to_numpy()
    rows = {state_col: states}
    sub_raw = raw[keep, :].to_memory()
    for program, genes in program_sets.items():
        present = [g for g in genes if g in symbol_to_var]
        if not present:
            rows[program] = np.full(keep.sum(), np.nan)
            continue
        expr = as_dense_gene_matrix(sub_raw, [symbol_to_var[g] for g in present])
        expr = np.log1p(np.clip(expr.astype(float), a_min=0, a_max=None))
        rows[program] = np.nanmean(expr, axis=1)
    return pd.DataFrame(rows)


def plot_program_violins(ax, cell_scores: pd.DataFrame, programs: list[str]) -> None:
    if cell_scores.empty or "cell_state_clean" not in cell_scores.columns:
        ax.text(0.5, 0.5, "Program scores pending", ha="center", va="center")
        ax.set_axis_off()
        return
    states = (
        cell_scores["cell_state_clean"]
        .astype(str)
        .value_counts()
        .head(6)
        .index.tolist()
    )
    available = [p for p in programs if p in cell_scores.columns]
    if not available or not states:
        ax.text(0.5, 0.5, "Program scores pending", ha="center", va="center")
        ax.set_axis_off()
        return
    positions = []
    data = []
    labels = []
    width = 0.7
    for i, program in enumerate(available):
        offset = i * (len(states) + 1)
        for j, state in enumerate(states):
            vals = cell_scores.loc[cell_scores["cell_state_clean"].astype(str) == state, program].dropna().to_numpy()
            if len(vals) == 0:
                continue
            pos = offset + j
            positions.append(pos)
            data.append(vals)
            if i == 0:
                labels.append(short_label(state, 14))
        if i == 0:
            tick_positions = [offset + j for j in range(len(states))]
            ax.set_xticks(tick_positions)
            ax.set_xticklabels(labels, rotation=50, ha="right")
    if not data:
        ax.text(0.5, 0.5, "Program scores pending", ha="center", va="center")
        ax.set_axis_off()
        return
    parts = ax.violinplot(data, positions=positions, widths=width, showmeans=False, showextrema=False)
    for body in parts["bodies"]:
        body.set_facecolor(OKABE_ITO["sky_blue"])
        body.set_edgecolor("#555555")
        body.set_alpha(0.75)
    for i, program in enumerate(available):
        offset = i * (len(states) + 1)
        ax.text(offset + (len(states) - 1) / 2, ax.get_ylim()[1] * 0.92, short_label(program, 12), ha="center", fontsize=5.5)
    ax.set_ylabel("Mean log1p program score")
    ax.set_title("Malignant program scores by state")


def plot_malignant_umap(ax, obs: pd.DataFrame) -> pd.Series:
    mal = obs[obs["cell_type_clean"].astype(str) == "Malignant"].copy()
    if mal.empty:
        ax.text(0.5, 0.5, "No malignant cells", ha="center", va="center")
        ax.set_axis_off()
        return pd.Series(dtype=int)
    plot_umap(ax, mal, "primary_driver_gene", "Malignant cells by driver", max_legend=6, point_size=3.2)
    counts = mal.get("treatment_state", pd.Series(index=mal.index, dtype=str)).astype(str).value_counts()
    order = [x for x in ["TN", "TX", "RD", "PD", "unknown"] if x in counts.index]
    if not order:
        order = list(counts.index[:5])
    inset = ax.inset_axes([0.03, 0.04, 0.33, 0.34])
    vals = counts.reindex(order).fillna(0).astype(int)
    inset.bar(np.arange(len(vals)), vals.values, color=OKABE_ITO["blue"])
    inset.set_title("State", fontsize=5.5)
    inset.set_xticks(np.arange(len(vals)))
    inset.set_xticklabels(vals.index, rotation=45, ha="right", fontsize=5)
    inset.set_yticks([])
    for spine in inset.spines.values():
        spine.set_linewidth(0.5)
    return vals


def as_dense_gene_matrix(adata: sc.AnnData, genes: list[str]) -> np.ndarray:
    x = adata[:, genes].X
    if sparse.issparse(x):
        return x.toarray()
    return np.asarray(x)


def prepare_deg_adata(raw_path: pathlib.Path, obs: pd.DataFrame, mask: pd.Series, group_col: str) -> sc.AnnData:
    raw = sc.read_h5ad(raw_path, backed="r")
    keep = mask.reindex(raw.obs_names, fill_value=False).astype(bool).to_numpy()
    sub = raw[keep, :].to_memory()
    raw.file.close()
    sub.obs[group_col] = obs.loc[sub.obs_names, group_col].astype(str).to_numpy()
    if "gene_symbol" in sub.var:
        sub.var_names = sub.var["gene_symbol"].astype(str)
        sub.var_names_make_unique()
    sc.pp.normalize_total(sub, target_sum=1e4)
    sc.pp.log1p(sub)
    return sub


def is_allowed_marker(gene: str) -> bool:
    upper = gene.upper()
    if upper.startswith(("MT-", "RPS", "RPL", "ERCC-")):
        return False
    if upper in {"MALAT1", "NEAT1", "XIST"}:
        return False
    return bool(re.match(r"^[A-Za-z0-9][A-Za-z0-9_.-]+$", gene))


def rank_markers(
    raw_path: pathlib.Path,
    obs: pd.DataFrame,
    group_col: str,
    groups: list[str],
    min_cells: int,
    top_per_group: int,
) -> pd.DataFrame:
    mask = obs[group_col].astype(str).isin(groups)
    counts = obs.loc[mask, group_col].astype(str).value_counts()
    groups = [g for g in groups if counts.get(g, 0) >= min_cells]
    if len(groups) < 2:
        return pd.DataFrame(columns=["group", "rank", "gene", "score", "logfoldchange", "pvals_adj"])
    sub = prepare_deg_adata(raw_path, obs, mask & obs[group_col].astype(str).isin(groups), group_col)
    sc.tl.rank_genes_groups(
        sub,
        groupby=group_col,
        groups=groups,
        method="t-test_overestim_var",
        n_genes=50,
        use_raw=False,
    )
    rows = []
    rg = sub.uns["rank_genes_groups"]

    def group_values(key: str, group: str, n: int) -> list[float]:
        if key not in rg:
            return [np.nan] * n
        values = rg[key]
        if hasattr(values, "dtype") and values.dtype.names and group in values.dtype.names:
            return list(values[group])
        if isinstance(values, pd.DataFrame) and group in values:
            return list(values[group])
        return [np.nan] * n

    for group in groups:
        names = list(rg["names"][group])
        scores = list(rg["scores"][group])
        logfc = group_values("logfoldchanges", group, len(names))
        padj = group_values("pvals_adj", group, len(names))
        rank = 0
        for i, gene in enumerate(names):
            gene = str(gene)
            if not is_allowed_marker(gene):
                continue
            rank += 1
            rows.append(
                {
                    "group": group,
                    "rank": rank,
                    "gene": gene,
                    "score": float(scores[i]) if i < len(scores) else np.nan,
                    "logfoldchange": float(logfc[i]) if i < len(logfc) else np.nan,
                    "pvals_adj": float(padj[i]) if i < len(padj) else np.nan,
                }
            )
            if rank >= top_per_group:
                break
    del sub
    gc.collect()
    return pd.DataFrame(rows)


def canonical_gene_list() -> list[str]:
    seen: set[str] = set()
    genes: list[str] = []
    for values in CANONICAL_MARKERS.values():
        for gene in values:
            if gene not in seen:
                genes.append(gene)
                seen.add(gene)
    return genes


def choose_marker_genes(symbol_to_var: dict[str, str], deg_df: pd.DataFrame, max_genes: int) -> tuple[list[str], list[str], list[str]]:
    missing = [g for g in canonical_gene_list() if g not in symbol_to_var]
    genes = [g for g in canonical_gene_list() if g in symbol_to_var]
    for gene in deg_df.get("gene", pd.Series(dtype=str)).astype(str):
        if gene in symbol_to_var and gene not in genes:
            genes.append(gene)
        if len(genes) >= max_genes:
            break
    plotted = genes[:max_genes]
    return plotted, missing, [g for g in genes if g not in canonical_gene_list()]


def compute_group_expression(
    raw: sc.AnnData,
    obs: pd.DataFrame,
    group_col: str,
    groups: list[str],
    gene_symbols: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    symbol_to_var = gene_symbol_map(raw)
    present = [g for g in gene_symbols if g in symbol_to_var]
    if not present:
        raise ValueError("No marker genes are present in raw Maynard gene symbols.")
    var_names = [symbol_to_var[g] for g in present]
    expr = as_dense_gene_matrix(raw, var_names)
    expr = np.log1p(np.clip(expr.astype(float), a_min=0, a_max=None))
    labels = obs.loc[raw.obs_names, group_col].astype(str)
    means = []
    pcts = []
    for group in groups:
        idx = (labels == group).to_numpy()
        if idx.sum() == 0:
            means.append(np.full(len(present), np.nan))
            pcts.append(np.full(len(present), np.nan))
            continue
        block = expr[idx]
        means.append(np.nanmean(block, axis=0))
        pcts.append((block > 0).mean(axis=0))
    mean_df = pd.DataFrame(means, index=groups, columns=present)
    pct_df = pd.DataFrame(pcts, index=groups, columns=present)
    return mean_df, pct_df, present


def zscore_by_column(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    std = out.std(axis=0, ddof=0).replace(0, np.nan)
    out = (out - out.mean(axis=0)) / std
    return out.fillna(0)


def plot_marker_dotplot(ax, mean_df: pd.DataFrame, pct_df: pd.DataFrame) -> None:
    z = zscore_by_column(mean_df).clip(-2, 2)
    x = np.arange(mean_df.shape[1])
    y = np.arange(mean_df.shape[0])
    xx, yy = np.meshgrid(x, y)
    sizes = 6 + pct_df.to_numpy().reshape(-1) * 58
    sca = ax.scatter(
        xx.reshape(-1),
        yy.reshape(-1),
        s=sizes,
        c=z.to_numpy().reshape(-1),
        cmap="viridis",
        vmin=-2,
        vmax=2,
        linewidths=0.1,
        edgecolors="0.4",
    )
    ax.set_xticks(x)
    ax.set_xticklabels(mean_df.columns, rotation=65, ha="right")
    ax.set_yticks(y)
    ax.set_yticklabels([short_label(v, 18) for v in mean_df.index])
    ax.set_title("Cell-type marker genes")
    ax.invert_yaxis()
    cb = ax.figure.colorbar(sca, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("Scaled mean")
    for pct in [0.25, 0.5, 0.75]:
        ax.scatter([], [], s=6 + pct * 58, c="0.7", edgecolors="0.4", linewidths=0.1, label=f"{int(pct * 100)}%")
    ax.legend(title="% cells", frameon=False, loc="upper left", bbox_to_anchor=(1.02, 0.35), borderaxespad=0)


def compute_program_scores(
    raw: sc.AnnData,
    obs: pd.DataFrame,
    state_col: str,
    states: list[str],
    state_marker_sets: OrderedDict[str, list[str]],
) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    symbol_to_var = gene_symbol_map(raw)
    labels = obs.loc[raw.obs_names, state_col].astype(str)
    rows = []
    used: dict[str, list[str]] = {}
    for program, genes in state_marker_sets.items():
        present = [g for g in genes if g in symbol_to_var]
        used[program] = present
        if not present:
            rows.append([np.nan] * len(states))
            continue
        expr = as_dense_gene_matrix(raw, [symbol_to_var[g] for g in present])
        expr = np.log1p(np.clip(expr.astype(float), a_min=0, a_max=None))
        values = []
        for state in states:
            idx = (labels == state).to_numpy()
            values.append(float(np.nanmean(expr[idx])) if idx.sum() else np.nan)
        rows.append(values)
    score_df = pd.DataFrame(rows, index=list(state_marker_sets.keys()), columns=states)
    return score_df, used


def add_deg_program_sets(programs: OrderedDict[str, list[str]], deg_df: pd.DataFrame, max_rows: int = 4) -> OrderedDict[str, list[str]]:
    out = OrderedDict(programs)
    if deg_df.empty:
        return out
    for group, sub in deg_df.groupby("group", observed=True):
        if len(out) >= len(programs) + max_rows:
            break
        genes = sub.sort_values("rank")["gene"].astype(str).head(3).tolist()
        if genes:
            out[f"DE {short_label(group, 12)}"] = genes
    return out


def plot_program_heatmap(ax, score_df: pd.DataFrame) -> None:
    mat = score_df.copy()
    row_std = mat.std(axis=1, ddof=0).replace(0, np.nan)
    mat = mat.sub(mat.mean(axis=1), axis=0).div(row_std, axis=0).fillna(0).clip(-2, 2)
    vmax = max(0.1, float(np.nanmax(np.abs(mat.to_numpy()))))
    im = ax.imshow(mat.to_numpy(), aspect="auto", cmap="coolwarm", vmin=-vmax, vmax=vmax)
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels([split_label(x, 13) for x in mat.columns], rotation=50, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels([short_label(x, 18) for x in mat.index])
    ax.set_title("Malignant-state programs")
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("Row z-score")


def metric_summary(result_dir: pathlib.Path) -> pd.DataFrame:
    root_results = result_dir.parent
    rows = []
    sciplex = read_csv(root_results / "metrics.csv")
    if not sciplex.empty:
        ood20 = sciplex[(sciplex["split"].astype(str) == "ood") & (sciplex["n_top"] == 20)]
        if ood20.empty:
            ood20 = sciplex[sciplex["split"].astype(str) == "ood"]
        rows.extend(
            [
                {"source": "sciPlex", "metric": "OOD mean R2", "value": ood20["r2_mean_deg"].median()},
                {"source": "sciPlex", "metric": "OOD logFC R2", "value": ood20["r2_mean_lfc_deg"].median()},
            ]
        )
    perline = read_csv(root_results / "perline_ood_drug.csv")
    if not perline.empty:
        rows.extend(
            [
                {"source": "Tahoe", "metric": "Per-line mean R2", "value": perline["r2_mean"].median()},
                {"source": "Tahoe", "metric": "Per-line logFC R2", "value": perline["r2_lfc"].median()},
            ]
        )
    fewshot = read_csv(root_results / "tahoe15_fewshot_cv.csv")
    if not fewshot.empty:
        mut = fewshot[fewshot["model"].astype(str) == "mutation"]
        rows.append({"source": "Tahoe", "metric": "Few-shot mut. logFC R2", "value": mut["r2_lfc"].median()})
    tissue = read_csv(result_dir / "celltype_driver_observed_validation.csv")
    if not tissue.empty:
        rows.extend(
            [
                {"source": "Maynard", "metric": "TX Pearson", "value": tissue["pearson_delta"].median()},
                {"source": "Maynard", "metric": "TX top100 overlap", "value": tissue["top100_up_overlap"].median()},
            ]
        )
    out = pd.DataFrame(rows)
    if out.empty:
        raise ValueError("No performance metrics were available for panel E.")
    return out


def plot_performance(ax, metrics: pd.DataFrame) -> None:
    colors = {"sciPlex": OKABE_ITO["blue"], "Tahoe": OKABE_ITO["orange"], "Maynard": OKABE_ITO["green"]}
    metrics = metrics.copy()
    metrics["label"] = metrics["source"] + "\n" + metrics["metric"].map(lambda x: short_label(x, 18))
    y = np.arange(len(metrics))[::-1]
    vals = metrics["value"].to_numpy(dtype=float)
    ax.axvline(0, color="0.3", lw=0.6)
    ax.barh(y, vals, color=[colors.get(x, "0.5") for x in metrics["source"]])
    ax.set_yticks(y)
    ax.set_yticklabels(metrics["label"])
    ax.set_xlabel("Median metric")
    ax.set_title("Model performance context")
    lo = min(-0.15, np.nanmin(vals) - 0.15)
    hi = max(1.0, np.nanmax(vals) + 0.15)
    ax.set_xlim(lo, hi)


def is_clinical_drug(name: str) -> bool:
    return any(pattern.lower() in str(name).lower() for pattern in CLINICAL_DRUG_PATTERNS)


def plot_prediction_heatmap(ax, pred: pd.DataFrame) -> pd.DataFrame:
    if pred.empty:
        raise ValueError("Prediction table is empty; cannot plot panel F.")
    pred = pred.copy()
    pred["driver_matched_drug"] = pred["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])
    pred["is_clinical_relevant"] = pred["drug"].map(is_clinical_drug)
    keep = pred[pred["driver_matched_drug"] | pred["is_clinical_relevant"]].copy()
    if keep.empty:
        keep = pred[pred["driver_matched_drug"]].copy()
    keep["driver_state"] = keep["primary_driver_gene"].astype(str) + " | " + keep["cell_state_clean"].astype(str)
    keep["drug_display"] = keep["drug"].map(drug_label)
    states = (
        keep.groupby("driver_state", observed=True)["n_tn_cells"]
        .max()
        .sort_values(ascending=False)
        .head(7)
        .index
    )
    drugs = (
        keep.groupby("drug_display", observed=True)["response_score"]
        .median()
        .sort_values(ascending=False)
        .head(8)
        .index
    )
    mat = (
        keep[keep["driver_state"].isin(states) & keep["drug_display"].isin(drugs)]
        .pivot_table(index="drug_display", columns="driver_state", values="response_score", aggfunc="median")
        .reindex(index=drugs, columns=states)
    )
    if mat.empty:
        raise ValueError("Driver/state prediction heatmap is empty after filtering.")
    im = ax.imshow(mat.fillna(0).to_numpy(), aspect="auto", cmap="magma")
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels([split_label(x.replace(" | ", " "), 14) for x in mat.columns], rotation=50, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels([short_label(x, 22) for x in mat.index])
    ax.set_title("Driver/state drug predictions")
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("Predicted delta L2")
    return keep


def markdown_series(series: pd.Series, name: str = "count") -> str:
    if series.empty:
        return "_None._"
    rows = [f"| label | {name} |", "|---|---:|"]
    for idx, value in series.items():
        rows.append(f"| {idx} | {value} |")
    return "\n".join(rows)


def markdown_frame(df: pd.DataFrame, max_rows: int = 80) -> str:
    if df.empty:
        return "_None._"
    show = df.head(max_rows).copy()
    cols = list(show.columns)
    rows = ["| " + " | ".join(map(str, cols)) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, row in show.iterrows():
        values = []
        for col in cols:
            value = row[col]
            if isinstance(value, float):
                values.append(f"{value:.4g}")
            else:
                values.append(str(value))
        rows.append("| " + " | ".join(values) + " |")
    if len(df) > max_rows:
        rows.append(f"| ... | {len(df) - max_rows} more rows |" + " |" * max(0, len(cols) - 2))
    return "\n".join(rows)


def display_path(path: pathlib.Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path.resolve())


def write_report(
    path: pathlib.Path,
    figure_paths: list[pathlib.Path],
    obs: pd.DataFrame,
    marker_genes: list[str],
    missing_markers: list[str],
    cell_deg: pd.DataFrame,
    state_deg: pd.DataFrame,
    program_genes: dict[str, list[str]],
    metrics: pd.DataFrame,
    pred_keep: pd.DataFrame,
    tx_counts: pd.Series,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cell_counts = obs["cell_type_clean_plot"].value_counts()
    driver_counts = obs.loc[obs["cell_type_clean"].astype(str) == "Malignant", "primary_driver_gene"].astype(str).value_counts()
    lines = [
        "# Maynard scRNA-seq story figure report",
        "",
        "## Outputs",
        *[f"- `{display_path(p)}`" for p in figure_paths],
        "",
        "## Cohort characterization",
        "",
        markdown_series(cell_counts, "cells"),
        "",
        "Malignant driver counts:",
        "",
        markdown_series(driver_counts, "cells"),
        "",
        "Treatment-state counts in malignant panel:",
        "",
        markdown_series(tx_counts, "cells") if len(tx_counts) else "_No treatment-state counts available._",
        "",
        "## Marker genes",
        f"- Marker genes plotted: {', '.join(marker_genes)}",
        f"- Missing canonical markers: {', '.join(missing_markers) if missing_markers else 'none'}",
        "",
        "Top data-driven cell-type markers:",
        "",
        markdown_frame(cell_deg) if not cell_deg.empty else "_No cell-type DEG markers computed._",
        "",
        "Top data-driven malignant-state markers:",
        "",
        markdown_frame(state_deg) if not state_deg.empty else "_No malignant-state DEG markers computed._",
        "",
        "Program genes used in malignant-state analysis:",
        "",
        *[f"- **{k}:** {', '.join(v) if v else 'none present'}" for k, v in program_genes.items()],
        "",
        "## Caveats",
        "- UMAP coordinates are the existing 3CA coordinates (`umap1`, `umap2`), not recomputed.",
        "- Marker expression uses raw 3CA genes; model predictions use Tahoe-harmonized V2 outputs.",
        "- Current clean treatment-state field contains TN/TX/unknown; RD/PD are not available as clean labels in V2 obs.",
        "- Maynard validation is program-level/observed-treatment validation, not controlled perturb-seq ground truth.",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    set_cell_style(font_size=6.3)
    v2 = sc.read_h5ad(args.v2, backed="r")
    raw = sc.read_h5ad(args.raw, backed="r")
    if not raw.obs_names.equals(v2.obs_names):
        raise ValueError("Raw Maynard and V2 Maynard obs_names do not align.")
    obs = v2.obs.copy()
    require_columns(obs, ["cell_type_clean", "cell_state_clean", "primary_driver_gene"], "Maynard V2 obs")
    patient_col = "patient_id" if "patient_id" in obs.columns else ("sample_id" if "sample_id" in obs.columns else None)
    if patient_col is None:
        raise ValueError("Maynard V2 obs needs patient_id or sample_id for cohort UMAP.")
    obs = finite_umap_obs(obs)
    obs["cell_type_clean_plot"] = major_categories(obs["cell_type_clean"], args.min_cells, args.max_cell_types)
    cell_groups = list(ordered_counts(obs["cell_type_clean_plot"], exclude={"Other", "unknown", "nan"}))
    if len(cell_groups) < 2:
        raise ValueError("Fewer than two cell-type groups available for marker plotting.")

    cell_deg = rank_markers(
        args.raw,
        obs,
        "cell_type_clean_plot",
        cell_groups,
        args.min_cells,
        args.top_deg_per_group,
    )
    marker_genes, missing_markers, added_deg_genes = choose_marker_genes(gene_symbol_map(raw), cell_deg, args.max_marker_genes)
    mean_df, pct_df, plotted_marker_genes = compute_group_expression(raw, obs, "cell_type_clean_plot", cell_groups, marker_genes)

    mal_obs = obs[obs["cell_type_clean"].astype(str) == "Malignant"].copy()
    state_counts = mal_obs["cell_state_clean"].astype(str).value_counts()
    malignant_states = [x for x in state_counts.index if state_counts[x] >= args.min_cells][:8]
    state_deg = rank_markers(
        args.raw,
        mal_obs,
        "cell_state_clean",
        malignant_states,
        args.min_cells,
        args.top_deg_per_group,
    )
    program_sets = add_deg_program_sets(MALIGNANT_PROGRAMS, state_deg, max_rows=4)
    program_scores, used_program_genes = compute_program_scores(raw, obs, "cell_state_clean", malignant_states, program_sets)
    mal_mask = obs["cell_type_clean"].astype(str) == "Malignant"
    violin_programs = ["EMT", "Alveolar", "IFN/MHC", "Cell cycle"]
    cell_program_scores = compute_cell_program_scores(raw, obs, mal_mask, MALIGNANT_PROGRAMS)

    fig, axes = plt.subplots(
        2,
        3,
        figsize=cell_figsize("full", height_mm=190),
        gridspec_kw={"height_ratios": [1.0, 1.05], "width_ratios": [1.0, 1.05, 1.12]},
    )
    ax = axes.ravel()
    plot_umap(ax[0], obs, "cell_type_clean_plot", "Maynard scRNA-seq")
    plot_malignant_patient_umap(ax[1], obs, patient_col)
    plot_malignant_state_umap(ax[2], obs)
    plot_marker_dotplot(ax[3], mean_df, pct_df)
    plot_program_violins(ax[4], cell_program_scores, violin_programs)
    tx_counts = plot_treatment_state_bar(ax[5], obs)
    pred_keep = pd.DataFrame()
    metrics = pd.DataFrame()
    for axis, label in zip(ax, "ABCDEF"):
        panel_label(axis, label, x=-0.14, y=1.04)
    fig.subplots_adjust(left=0.08, right=0.975, bottom=0.16, top=0.94, wspace=0.82, hspace=0.88)
    figure_paths = save_cell_figure(fig, args.stem, args.outdir)
    plt.close(fig)

    marker_path = args.result_dir / "maynard_scrna_story_markers.csv"
    marker_rows = []
    for gene in plotted_marker_genes:
        marker_rows.append({"source": "plotted", "group": "", "rank": "", "gene": gene})
    for source, df in [("cell_type_deg", cell_deg), ("malignant_state_deg", state_deg)]:
        for _, row in df.iterrows():
            marker_rows.append({"source": source, "group": row["group"], "rank": int(row["rank"]), "gene": row["gene"]})
    pd.DataFrame(marker_rows).to_csv(marker_path, index=False)

    report_path = args.result_dir / "MAYNARD_SCRNA_STORY_FIGURE_REPORT.md"
    write_report(
        report_path,
        figure_paths,
        obs,
        plotted_marker_genes,
        missing_markers,
        cell_deg,
        state_deg,
        used_program_genes,
        metrics,
        pred_keep,
        tx_counts,
    )
    for path in figure_paths:
        print(f"wrote {path}")
    print(f"wrote {marker_path}")
    print(f"wrote {report_path}")
    if added_deg_genes:
        print("added data-driven genes:", ", ".join(added_deg_genes))


if __name__ == "__main__":
    main()
