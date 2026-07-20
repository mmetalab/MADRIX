#!/usr/bin/env python3
"""Figure 5 — LOPO tissue validation."""

from __future__ import annotations

import pathlib
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style
from figure_registry import MAIN_DIR
from figures.data_loaders import compute_snapshot_metrics, load_lopo_bio, load_lopo_state, load_lopo_summary
from figures.metrics_contract import assert_approx
from figures.panels.common import annotate_headline

STEM = "sec3b_maynard_lopo"
LOPO_DIR = pathlib.Path(__file__).resolve().parents[2] / "madrix" / "results" / "tissue_maynard_lopo"


def _short_state(value: object, max_len: int = 18) -> str:
    text = str(value).replace("Interferon/MHC-II (I)", "IFN/MHC")
    text = text.replace("Protein maturation", "Protein mat.")
    text = text.replace("MP41 (Unassigned)", "MP41")
    text = re.sub(r"\s+", " ", text).strip()
    return text if len(text) <= max_len else text[: max_len - 1] + "."


def _plot_lopo_summary(ax, summary: pd.DataFrame, pooled_median: float) -> None:
    sub = summary.sort_values("holdout_patient")
    y = np.arange(len(sub))
    pooled = sub["pooled_driver_state_class_median_pearson"].fillna(0)
    strict = sub["strict_patient_state_drug_median_pearson"]
    ax.barh(y - 0.18, pooled, height=0.34, color=OKABE_ITO["blue"], label="Pooled Pearson")
    mask = strict.notna()
    if mask.any():
        ax.scatter(strict[mask], y[mask] + 0.18, s=28, color=OKABE_ITO["vermillion"], zorder=3, label="Strict Pearson")
    ax.axvline(0, color="#999999", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(sub["holdout_patient"])
    ax.set_xlabel("Median Pearson ΔX")
    ax.set_title("Leave-one-patient-out validation")
    ax.legend(frameon=False, loc="lower right", fontsize=6)
    annotate_headline(ax, f"LOPO pooled = {pooled_median:.4f}")


def _plot_emt_scatter(ax, bio: pd.DataFrame, emt_r: float) -> None:
    matched = bio[bio["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])].copy()
    pred, obs = matched["pred_prog_EMT"], matched["obs_prog_EMT"]
    ok = pred.notna() & obs.notna()
    x = pred[ok].to_numpy(dtype=float)
    y = obs[ok].to_numpy(dtype=float)
    lims = [min(x.min(), y.min()) - 0.05, max(x.max(), y.max()) + 0.05]
    ax.scatter(x, y, s=14, color=OKABE_ITO["blue"], alpha=0.65, linewidth=0)
    ax.plot(lims, lims, "--", color="#888888", lw=0.7)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("Predicted EMT program")
    ax.set_ylabel("Observed EMT program")
    ax.set_title(f"EMT pred–obs (r = {emt_r:.3f})")


def _plot_state_heatmap(ax, state_df: pd.DataFrame) -> None:
    pooled = state_df[state_df["validation_scope"] == "pooled_driver_state_class"].copy()
    pooled = pooled[pooled["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])]
    focus = pooled[pooled["holdout_patient"].isin(["TH248", "TH231", "TH226"])]
    if focus.empty:
        focus = pooled
    mat = focus.pivot_table(index="cell_state_clean", columns="holdout_patient", values="pearson_delta", aggfunc="median")
    mat = mat.loc[mat.mean(axis=1, skipna=True).sort_values(ascending=False).index]
    vmax = max(0.35, np.nanpercentile(np.abs(mat.values), 95))
    im = ax.imshow(mat.values, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels(mat.columns, rotation=45, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels([_short_state(x) for x in mat.index])
    ax.set_title("State-stratified Pearson ΔX")
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("Pearson")


def _plot_th226_genes(ax, bio: pd.DataFrame, th226_r: float) -> None:
    row = bio[(bio["holdout_patient"] == "TH226") & (bio["validation_scope"] == "strict_patient_state_drug")]
    if row.empty:
        ax.text(0.5, 0.5, "TH226 strict case pending", ha="center", va="center")
        ax.set_axis_off()
        return
    r = row.iloc[0]
    shared_down = [g for g in str(r.get("shared_down_top20", "")).split(";") if g]
    shared_up = [g for g in str(r.get("shared_up_top20", "")).split(";") if g]
    labels = shared_down[:8] + shared_up[:4]
    kinds = ["down"] * min(8, len(shared_down)) + ["up"] * min(4, len(shared_up))
    y = np.arange(len(labels))
    colors = [OKABE_ITO["blue"] if k == "down" else OKABE_ITO["orange"] for k in kinds]
    ax.barh(y, [1] * len(labels), color=colors)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xticks([])
    ax.set_title(f"TH226 osimertinib (r = {th226_r:.3f})")


def build_figure(snap: dict | None = None):
    snap = compute_snapshot_metrics() if snap is None else snap
    summary = load_lopo_summary()
    state_df = load_lopo_state()
    bio = load_lopo_bio()
    set_cell_style()
    fig, axes = plt.subplots(2, 2, figsize=cell_figsize("full", height_mm=180))
    _plot_lopo_summary(axes[0, 0], summary, snap["lopo_pooled_pearson_deltaX"])
    _plot_emt_scatter(axes[0, 1], bio, snap["emt_program_pred_obs_r_driver_matched"])
    _plot_state_heatmap(axes[1, 0], state_df)
    _plot_th226_genes(axes[1, 1], bio, snap["lopo_strict_th226_osimertinib_pearson"])
    for ax, label in zip(axes.ravel(), "ABCD"):
        panel_label(ax, label)
    fig.tight_layout()
    return fig, snap


def build_and_save(outdir: pathlib.Path = MAIN_DIR, assert_metrics: bool = True) -> list[pathlib.Path]:
    snap = compute_snapshot_metrics()
    if assert_metrics:
        assert_approx("lopo_pooled_pearson_deltaX", snap["lopo_pooled_pearson_deltaX"])
        assert_approx("emt_program_pred_obs_r_driver_matched", snap["emt_program_pred_obs_r_driver_matched"])
        assert_approx("lopo_strict_th226_osimertinib_pearson", snap["lopo_strict_th226_osimertinib_pearson"])
        assert_approx("th248_respiration_best_pearson", snap["th248_respiration_best_pearson"])
    fig, _ = build_figure(snap=snap)
    paths = save_cell_figure(fig, STEM, outdir=outdir)
    plt.close(fig)
    return paths


if __name__ == "__main__":
    for p in build_and_save():
        print(f"wrote {p}")
