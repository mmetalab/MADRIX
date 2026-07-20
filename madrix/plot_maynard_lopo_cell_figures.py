#!/usr/bin/env python3
"""Cell Press figures for Maynard LOPO tissue validation and biology."""

from __future__ import annotations

import argparse
import pathlib
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cell_figure_style import OKABE_ITO, cell_figsize, panel_label, save_cell_figure, set_cell_style

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_LOPO = ROOT / "madrix" / "results" / "tissue_maynard_lopo"
from figure_registry import MAIN_DIR as DEFAULT_OUTDIR


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot Maynard LOPO Cell-style figures.")
    p.add_argument("--lopo-dir", type=pathlib.Path, default=DEFAULT_LOPO)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUTDIR)
    return p.parse_args()


def short_state(value: object, max_len: int = 18) -> str:
    text = str(value).replace("Interferon/MHC-II (I)", "IFN/MHC")
    text = text.replace("Protein maturation", "Protein mat.")
    text = text.replace("MP41 (Unassigned)", "MP41")
    text = re.sub(r"\s+", " ", text).strip()
    return text if len(text) <= max_len else text[: max_len - 1] + "."


def read_csv(path: pathlib.Path) -> pd.DataFrame:
    return pd.read_csv(path) if path.exists() else pd.DataFrame()


def plot_lopo_summary(ax, summary: pd.DataFrame) -> None:
    if summary.empty:
        ax.text(0.5, 0.5, "LOPO summary pending", ha="center", va="center")
        ax.set_axis_off()
        return
    sub = summary.sort_values("holdout_patient").copy()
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


def plot_state_heatmap(ax, state_df: pd.DataFrame) -> None:
    if state_df.empty:
        ax.text(0.5, 0.5, "State validation pending", ha="center", va="center")
        ax.set_axis_off()
        return
    pooled = state_df[state_df["validation_scope"] == "pooled_driver_state_class"].copy()
    pooled = pooled[pooled["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])]
    focus = pooled[pooled["holdout_patient"].isin(["TH248", "TH231", "TH226"])].copy()
    if focus.empty:
        focus = pooled.copy()
    mat = focus.pivot_table(
        index="cell_state_clean",
        columns="holdout_patient",
        values="pearson_delta",
        aggfunc="median",
    )
    mat = mat.loc[mat.mean(axis=1, skipna=True).sort_values(ascending=False).index]
    vmax = max(0.35, np.nanpercentile(np.abs(mat.values), 95))
    im = ax.imshow(mat.values, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels(mat.columns, rotation=45, ha="right")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels([short_state(x) for x in mat.index])
    ax.set_title("State-stratified Pearson ΔX")
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("Pearson")


def plot_emt_scatter(ax, bio: pd.DataFrame) -> None:
    if bio.empty:
        ax.text(0.5, 0.5, "Program data pending", ha="center", va="center")
        ax.set_axis_off()
        return
    matched = bio[bio["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])].copy()
    pred = matched["pred_prog_EMT"]
    obs = matched["obs_prog_EMT"]
    ok = pred.notna() & obs.notna()
    if int(ok.sum()) < 5:
        ax.text(0.5, 0.5, "EMT program data pending", ha="center", va="center")
        ax.set_axis_off()
        return
    x = pred[ok].to_numpy(dtype=float)
    y = obs[ok].to_numpy(dtype=float)
    r = float(np.corrcoef(x, y)[0, 1])
    lims = [min(x.min(), y.min()) - 0.05, max(x.max(), y.max()) + 0.05]
    ax.scatter(x, y, s=14, color=OKABE_ITO["blue"], alpha=0.65, linewidth=0)
    ax.plot(lims, lims, "--", color="#888888", lw=0.7)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("Predicted EMT program")
    ax.set_ylabel("Observed EMT program")
    ax.set_title(f"EMT pred–obs (r = {r:.3f})")


def plot_program_concordance(ax, bio: pd.DataFrame) -> None:
    if bio.empty:
        ax.text(0.5, 0.5, "Program data pending", ha="center", va="center")
        ax.set_axis_off()
        return
    matched = bio[bio["driver_matched_drug"].astype(str).str.lower().isin(["true", "1"])]
    programs = ["EMT", "stress_apoptosis", "alveolar_epithelial", "squamous_keratin", "IFN_MHC", "MAPK_RTK"]
    rows = []
    for prog in programs:
        pred = matched[f"pred_prog_{prog}"]
        obs = matched[f"obs_prog_{prog}"]
        ok = pred.notna() & obs.notna()
        if int(ok.sum()) < 5:
            continue
        rows.append({"program": prog.replace("_", "/"), "corr": float(pred[ok].corr(obs[ok]))})
    df = pd.DataFrame(rows).sort_values("corr", ascending=True)
    if df.empty:
        ax.text(0.5, 0.5, "No program concordance", ha="center", va="center")
        ax.set_axis_off()
        return
    colors = [OKABE_ITO["green"] if v > 0 else OKABE_ITO["vermillion"] for v in df["corr"]]
    ax.barh(df["program"], df["corr"], color=colors)
    ax.axvline(0, color="#999999", lw=0.6)
    ax.set_xlabel("Pred–obs program correlation")
    ax.set_title("Gene-program concordance")


def plot_th226_genes(ax, bio: pd.DataFrame) -> None:
    row = bio[
        (bio["holdout_patient"] == "TH226")
        & (bio["validation_scope"] == "strict_patient_state_drug")
    ]
    if row.empty:
        ax.text(0.5, 0.5, "TH226 strict case pending", ha="center", va="center")
        ax.set_axis_off()
        return
    r = row.iloc[0]
    shared_down = [g for g in str(r.get("shared_down_top20", "")).split(";") if g]
    shared_up = [g for g in str(r.get("shared_up_top20", "")).split(";") if g]
    labels = shared_down[:8] + shared_up[:4]
    kinds = ["down"] * min(8, len(shared_down)) + ["up"] * min(4, len(shared_up))
    if not labels:
        ax.text(0.5, 0.5, "No shared genes", ha="center", va="center")
        ax.set_axis_off()
        return
    y = np.arange(len(labels))
    colors = [OKABE_ITO["blue"] if k == "down" else OKABE_ITO["orange"] for k in kinds]
    ax.barh(y, [1] * len(labels), color=colors)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xticks([])
    ax.set_title(f"TH226 osimertinib shared genes (r={r['pearson_delta']:.2f})")


def main() -> None:
    import warnings

    warnings.warn(
        "plot_maynard_lopo_cell_figures.py is deprecated; use figures/sec3b_maynard_lopo.py",
        DeprecationWarning,
        stacklevel=1,
    )
    args = parse_args()
    set_cell_style()
    args.outdir.mkdir(parents=True, exist_ok=True)

    summary = read_csv(args.lopo_dir / "lopo_cv_summary.csv")
    state_df = read_csv(args.lopo_dir / "lopo_state_validation.csv")
    bio = read_csv(args.lopo_dir / "lopo_biological_gene_programs.csv")

    fig, axes = plt.subplots(2, 2, figsize=cell_figsize("full", height_mm=180))
    plot_lopo_summary(axes[0, 0], summary)
    plot_emt_scatter(axes[0, 1], bio)
    plot_state_heatmap(axes[1, 0], state_df)
    plot_th226_genes(axes[1, 1], bio)
    for ax, label in zip(axes.ravel(), "ABCD"):
        panel_label(ax, label)
    fig.tight_layout()
    stem = "sec3b_maynard_lopo"
    save_cell_figure(fig, stem, outdir=args.outdir, formats=("pdf", "png", "tiff"))
    plt.close(fig)
    print(f"wrote {args.outdir / stem}")


if __name__ == "__main__":
    main()
