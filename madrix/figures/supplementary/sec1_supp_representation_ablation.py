"""Supplementary §1 — MoLFormer vs Morgan representation ablation on OOD split."""

from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import SUPP_DIR
from figures.data_loaders import RESULTS, load_metrics_top20
from figures.metrics_contract import CANONICAL, assert_approx

STEM = "sec1_supp_representation_ablation"


def _ood_summary(metrics: pd.DataFrame, label: str) -> dict:
    ood = metrics[(metrics["split"] == "ood") & (metrics["n_top"] == 20)]
    return {
        "representation": label,
        "median_r2_logfc": float(ood["r2_mean_lfc_deg"].median()),
        "median_r2_mean": float(ood["r2_mean_deg"].median()),
    }


def build_figure():
    mol = load_metrics_top20()
    morgan_path = RESULTS / "sciplex_morgan_metrics.csv"
    if not morgan_path.exists():
        raise FileNotFoundError(
            f"Morgan ablation metrics missing: {morgan_path}. Run: python madrix/run_sciplex_morgan_ablation.py"
        )
    morgan = pd.read_csv(morgan_path)
    morgan = morgan[morgan["n_top"] == 20].copy()
    summaries = [_ood_summary(mol, "MoLFormer"), _ood_summary(morgan, "Morgan")]
    set_cell_style()
    fig, axs = plt.subplots(1, 2, figsize=cell_figsize("full", height_mm=72))
    labels = [s["representation"] for s in summaries]
    x = np.arange(len(labels))
    w = 0.35

    ax = axs[0]
    vals = [s["median_r2_logfc"] for s in summaries]
    bars = ax.bar(x, vals, color=[OKABE_ITO["blue"], OKABE_ITO["vermillion"]], width=0.55)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Median R² logFC (OOD, top-20 DEG)")
    ax.set_title("Unseen-compound split")
    for bar, val in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2, val + 0.03, f"{val:.3f}", ha="center", fontsize=6)
    panel_label(ax, "A")

    ax = axs[1]
    mol_ood = mol[mol["split"] == "ood"].groupby("drug", observed=True)["r2_mean_lfc_deg"].median()
    morgan_ood = morgan[morgan["split"] == "ood"].groupby("drug", observed=True)["r2_mean_lfc_deg"].median()
    paired = pd.concat([mol_ood.rename("molformer"), morgan_ood.rename("morgan")], axis=1).dropna()
    y = np.arange(len(paired))
    ax.scatter(paired["molformer"], paired["morgan"], s=22, c=OKABE_ITO["blue"], alpha=0.85)
    lims = [
        min(paired["molformer"].min(), paired["morgan"].min()) - 0.1,
        max(paired["molformer"].max(), paired["morgan"].max()) + 0.1,
    ]
    ax.plot(lims, lims, "--", color="#888888", lw=0.6)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("MoLFormer R² logFC")
    ax.set_ylabel("Morgan R² logFC")
    ax.set_title(f"Per-drug OOD ({len(paired)} drugs)")
    panel_label(ax, "B")
    fig.subplots_adjust(wspace=0.35)
    return fig


def build_and_save(outdir: pathlib.Path = SUPP_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    if assert_metrics:
        snap_mol = float(load_metrics_top20().loc[lambda d: d["split"] == "ood", "r2_mean_lfc_deg"].median())
        assert_approx("sci_plex_ood_logfc_median", snap_mol)
        summary_path = RESULTS / "sciplex_morgan_summary.csv"
        if summary_path.exists() and "sci_plex_morgan_ood_logfc_median" in CANONICAL:
            morgan_med = float(pd.read_csv(summary_path)["ood_median_r2_logfc"].iloc[0])
            assert_approx("sci_plex_morgan_ood_logfc_median", morgan_med)
    fig = build_figure()
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths
