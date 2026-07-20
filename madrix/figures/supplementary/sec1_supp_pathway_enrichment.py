"""Supplementary §1 — pathway enrichment for Givinostat OOD exemplar."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import hypergeom

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import SUPP_DIR
from figures.metrics_contract import assert_approx
from figures.data_loaders import compute_snapshot_metrics
from figures.prediction_utils import drug_logfc_vectors

STEM = "sec1_supp_pathway_enrichment"
DRUG = "Givinostat (ITF2357)"

# Minimal MSigDB Hallmark subsets (gene symbols, uppercase)
HALLMARK = {
    "EMT": {
        "VIM", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "FN1", "CDH2", "MMP2", "MMP9",
        "COL1A1", "COL3A1", "TGFB1", "ITGA5", "SPARC",
    },
    "Hypoxia": {
        "VEGFA", "LDHA", "PGK1", "SLC2A1", "ENO1", "CA9", "BNIP3", "PDK1", "ADM", "NDRG1",
    },
    "Apoptosis": {
        "BAX", "BAK1", "BID", "CASP3", "CASP8", "CASP9", "FAS", "TNFRSF10B", "BBC3", "PMAIP1",
    },
    "Cell cycle": {
        "MKI67", "PCNA", "CDK1", "CCNB1", "CCNA2", "CDC20", "BUB1", "AURKA", "PLK1", "TOP2A",
    },
    "Epigenetic silencing": {
        "HDAC1", "HDAC2", "HDAC3", "EZH2", "DNMT1", "SUZ12", "RCOR1", "SAP30", "MTA1", "RBBP4",
    },
}


def _ora_pvalues(up_genes: set[str], universe: set[str]) -> dict[str, float]:
    N = len(universe)
    K = len(up_genes & universe)
    out = {}
    for name, pathway in HALLMARK.items():
        pathway = {g.upper() for g in pathway} & universe
        n = len(pathway)
        k = len(up_genes & pathway)
        if n == 0 or K == 0:
            out[name] = 1.0
            continue
        p = hypergeom.sf(k - 1, N, n, K) if k > 0 else 1.0
        out[name] = float(min(p, 1.0))
    return out


def build_figure():
    true_lfc, pred_lfc, genes, r2, pr = drug_logfc_vectors(DRUG, dose=10000.0, n_top=50)
    genes_upper = [g.upper() for g in genes]
    universe = set(genes_upper)
    up_true = {g for g, v in zip(genes_upper, true_lfc) if v > 0}
    up_pred = {g for g, v in zip(genes_upper, pred_lfc) if v > 0}
    p_true = _ora_pvalues(up_true, universe)
    p_pred = _ora_pvalues(up_pred, universe)
    names = list(HALLMARK.keys())
    neglog_true = [-np.log10(max(p_true[n], 1e-6)) for n in names]
    neglog_pred = [-np.log10(max(p_pred[n], 1e-6)) for n in names]

    set_cell_style()
    fig, axs = plt.subplots(1, 2, figsize=cell_figsize("full", height_mm=85))
    y = np.arange(len(names))

    ax = axs[0]
    top_n = 15
    idx = np.argsort(true_lfc)[-top_n:]
    ax.barh(np.arange(top_n), true_lfc[idx], color=OKABE_ITO["blue"], alpha=0.85, height=0.4, label="True")
    ax.barh(np.arange(top_n) + 0.4, pred_lfc[idx], color=OKABE_ITO["vermillion"], alpha=0.85, height=0.4, label="Pred")
    ax.set_yticks(np.arange(top_n) + 0.2)
    ax.set_yticklabels([genes[i][:12] for i in idx], fontsize=5)
    ax.axvline(0, color="#888888", lw=0.6)
    ax.set_xlabel("logFC (top up genes)")
    ax.set_title(f"{DRUG.split('(')[0].strip()} @ 10 µM (OOD)\nR²={r2:.2f}, r={pr:.2f}")
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    panel_label(ax, "A")

    ax = axs[1]
    w = 0.35
    ax.barh(y - w / 2, neglog_true, height=w, color=OKABE_ITO["blue"], alpha=0.85, label="True up")
    ax.barh(y + w / 2, neglog_pred, height=w, color=OKABE_ITO["vermillion"], alpha=0.85, label="Pred up")
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=6)
    ax.set_xlabel("-log10 ORA p-value")
    ax.set_title("Hallmark overlap (top-50 DEG universe)")
    ax.legend(frameon=False, fontsize=6)
    panel_label(ax, "B")
    fig.subplots_adjust(wspace=0.45, left=0.22)
    return fig


def build_and_save(outdir: pathlib.Path = SUPP_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    if assert_metrics:
        snap = compute_snapshot_metrics()
        assert_approx("givinostat_10uM_ood_logfc_r2", snap["givinostat_10uM_ood_logfc_r2"])
    fig = build_figure()
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths
