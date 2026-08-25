"""Plotting helpers used by the Figure 2-5 reproduction notebooks.

The functions in this module are intentionally data-frame driven: notebooks load
small, frozen caches and pass them in explicitly.  Nothing here downloads data,
trains a model, or reads the historical results tree.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
from scipy import stats


BLUE = "#0072B2"
CYAN = "#56B4E9"
GREEN = "#009E73"
ORANGE = "#E69F00"
RED = "#D55E00"
PURPLE = "#CC79A7"
YELLOW = "#F0E442"
GREY = "#777777"

MUTATION_CONTEXT_COLORS = {
    "KRAS/STK11/TP53": RED,
    "KRAS/STK11": ORANGE,
    "KRAS/TP53": PURPLE,
    "KRAS other": YELLOW,
    "KRAS WT": GREY,
}


def set_style(font_size: float = 7.0) -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans"],
            "font.size": font_size,
            "axes.titlesize": font_size,
            "axes.labelsize": font_size,
            "xtick.labelsize": font_size,
            "ytick.labelsize": font_size,
            "legend.fontsize": max(5.0, font_size - 1),
            "axes.linewidth": 0.75,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def save_panel(fig: plt.Figure, outdir: Path, stem: str) -> list[Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    written = []
    for ext, dpi in (("pdf", None), ("png", 300)):
        path = outdir / f"{stem}.{ext}"
        fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
        written.append(path)
    return written


def plot_f2_oncoprint(matrix: pd.DataFrame) -> plt.Figure:
    set_style(7)
    meta = {"cell_line", "row_order"}
    genes = [c for c in matrix.columns if c not in meta]
    mat = matrix.sort_values("row_order").set_index("cell_line")[genes].astype(int)
    categories = {
        "RTK/RAS/MAPK": {"KRAS", "EGFR", "NF1", "MET", "BRAF", "ALK", "ROS1", "RET", "ERBB2", "FGFR1", "FGFR3"},
        "PI3K/PTEN": {"PIK3CA", "PTEN"},
        "Cell cycle/TSG": {"TP53", "CDKN2A", "CDKN2B", "RB1", "MYC", "CCND1"},
        "Chromatin": {"SMARCA4", "ARID1A"},
        "Oxidative/LKB1": {"STK11", "KEAP1", "NFE2L2"},
        "Other": {"NOTCH1", "FAT1", "MDM2", "SOX2", "TERT", "ATM"},
    }
    colors = {
        "RTK/RAS/MAPK": RED,
        "PI3K/PTEN": PURPLE,
        "Cell cycle/TSG": GREEN,
        "Chromatin": ORANGE,
        "Oxidative/LKB1": YELLOW,
        "Other": GREY,
    }
    gene_cat = {g: next((c for c, members in categories.items() if g in members), "Other") for g in genes}
    fig, ax = plt.subplots(figsize=(7.2, 3.1))
    for i, line in enumerate(mat.index):
        for j, gene in enumerate(genes):
            color = colors[gene_cat[gene]] if mat.loc[line, gene] else "#EEEEEE"
            ax.add_patch(plt.Rectangle((j, i), 1, 1, color=color, ec="white", lw=0.45))
    ax.set_xlim(0, len(genes)); ax.set_ylim(len(mat), 0)
    ax.set_xticks(np.arange(len(genes)) + 0.5); ax.set_xticklabels(genes, rotation=90)
    ax.set_yticks(np.arange(len(mat)) + 0.5); ax.set_yticklabels(mat.index)
    ax.tick_params(left=False, bottom=False)
    ax.set_xlabel("Driver gene"); ax.set_ylabel("Cell line")
    ax.set_title("Tahoe-15 driver-gene mutation status", pad=4)
    for spine in ax.spines.values(): spine.set_visible(False)
    present = [c for c in categories if any(gene_cat[g] == c for g in genes)]
    handles = [mpatches.Patch(facecolor=colors[c], label=c) for c in present]
    handles.append(mpatches.Patch(facecolor="#EEEEEE", label="Wild type"))
    ax.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.subplots_adjust(left=0.16, right=0.80, bottom=0.25, top=0.90)
    return fig


def plot_f2_umap(coords: pd.DataFrame) -> plt.Figure:
    set_style(7)
    fig, ax = plt.subplots(figsize=(7.2, 3.1))
    for label, color in MUTATION_CONTEXT_COLORS.items():
        sub = coords[coords["mutation_context"] == label]
        if len(sub):
            ax.scatter(sub.umap_1, sub.umap_2, s=0.5, color=color, alpha=0.40,
                       linewidth=0, rasterized=True, label=label)
    for line, sub in coords.groupby("cell_line", sort=True):
        ax.text(sub.umap_1.mean(), sub.umap_2.mean(),
                f"{line}\n{int(sub.driver_burden.iloc[0])} drivers",
                ha="center", va="center", fontsize=5)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title("Tahoe lung expression by mutation context", pad=4)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5),
              markerscale=4, title="Mutation context")
    fig.subplots_adjust(left=0.10, right=0.78, bottom=0.12, top=0.92)
    return fig


def plot_f2_moa(counts: pd.DataFrame, dataset: str, color: str) -> plt.Figure:
    set_style(7)
    sub = counts[counts.dataset == dataset].sort_values("rank")
    height = max(2.3, 0.22 * len(sub) + 0.8)
    fig, ax = plt.subplots(figsize=(3.5, height))
    y = np.arange(len(sub))
    ax.barh(y, sub["count"], color=color, height=0.7)
    ax.set_yticks(y); ax.set_yticklabels(sub["label"]); ax.invert_yaxis()
    ax.set_xlabel("# Drugs"); ax.set_title(f"{dataset} Drug MOA Distribution", pad=4)
    xmax = max(sub["count"].max() * 1.12, sub["count"].max() + 2)
    ax.set_xlim(0, xmax)
    for yi, value in zip(y, sub["count"]):
        ax.text(value + xmax * 0.012, yi, str(int(value)), va="center", color="0.25")
    ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(left=0.42, right=0.92, bottom=0.14, top=0.88)
    return fig


def canonical_fewshot(cv: pd.DataFrame) -> pd.DataFrame:
    out = cv.copy()
    if "genotype_mode" in out and (out.genotype_mode.astype(str) == "binary30").any():
        out = out[out.genotype_mode.astype(str) == "binary30"]
    if "n_top" in out and (out.n_top == 20).any(): out = out[out.n_top == 20]
    if "epochs" in out and (out.epochs == 120).any(): out = out[out.epochs == 120]
    if "deg_mode" in out and out.deg_mode.notna().any():
        out = out[out.deg_mode.isna() | (out.deg_mode.astype(str) == "rank_topn")]
    return out


def rank_top20(df: pd.DataFrame) -> pd.DataFrame:
    out = df[df.n_top == 20].copy()
    if "deg_mode" in out: out = out[out.deg_mode.astype(str) == "rank_topn"]
    return out


def figure3_drug_counts(metrics: pd.DataFrame, perline: pd.DataFrame) -> pd.DataFrame:
    sci = rank_top20(metrics)
    tahoe = rank_top20(perline)
    rows = []
    rows.append({"cell_line": "A549 (sci-Plex)", "count": int(sci.split.isin(["valid", "ood"]).sum())})
    for line, sub in tahoe[tahoe.split.isin(["valid", "ood"])].groupby("line"):
        rows.append({"cell_line": str(line), "count": int(len(sub))})
    return pd.DataFrame(rows)


def plot_f3_pie(counts: pd.DataFrame) -> plt.Figure:
    set_style(7)
    counts = counts.sort_values("cell_line").reset_index(drop=True)
    cmap = plt.get_cmap("tab20")
    colors = [cmap(i / max(len(counts) - 1, 1)) for i in range(len(counts))]
    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    ax.pie(counts["count"], colors=colors, startangle=90, counterclock=False,
           wedgeprops={"linewidth": 0.4, "edgecolor": "#333"},
           labels=[str(x) if x >= 5 else "" for x in counts["count"]],
           labeldistance=0.72, textprops={"fontsize": 6})
    handles = [mpatches.Patch(facecolor=colors[i], edgecolor="#333", label=line)
               for i, line in enumerate(counts.cell_line)]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(0.73, 0.5),
               fontsize=5, frameon=False)
    ax.set_aspect("equal")
    fig.subplots_adjust(left=0.02, right=0.70, top=0.98, bottom=0.02)
    return fig


def fewshot_summary(cv: pd.DataFrame, metric: str) -> pd.DataFrame:
    cv = canonical_fewshot(cv)
    return (cv.groupby(["target_line", "model"])[metric]
            .agg(value="median", lo=lambda x: x.quantile(.25), hi=lambda x: x.quantile(.75))
            .reset_index())


def plot_f3_grouped(cv: pd.DataFrame, metric: str, label: str) -> plt.Figure:
    set_style(7)
    tab = fewshot_summary(cv, metric)
    pivot = tab.pivot(index="target_line", columns="model", values="value")
    order = pivot.mutation.sort_values(ascending=False).index.tolist()
    y = np.arange(len(order)); h = .34
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    for model, offset, color in (("free", -h/2, "#50699B"), ("mutation", h/2, "#49A6B8")):
        indexed = tab[tab.model == model].set_index("target_line").loc[order]
        vals = indexed.value.to_numpy()
        xerr = np.vstack([vals-indexed.lo.to_numpy(), indexed.hi.to_numpy()-vals])
        ax.barh(y+offset, vals, height=h, color=color, label=model.title())
        ax.errorbar(vals, y+offset, xerr=xerr, fmt="none", ecolor="#333", lw=.5, capsize=1.5)
    ax.set_yticks(y); ax.set_yticklabels(order); ax.invert_yaxis()
    ax.set_xlabel(label); ax.legend(frameon=False, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(left=.20, right=.97, bottom=.14, top=.96)
    return fig


def plot_f3_slope(cv: pd.DataFrame, metric: str, label: str) -> plt.Figure:
    set_style(7)
    tab = fewshot_summary(cv, metric)
    pivot = tab.pivot(index="target_line", columns="model", values="value").dropna()
    order = pivot.mutation.sort_values(ascending=False).index.tolist()
    fig, ax = plt.subplots(figsize=(4.4, 4.8)); y = np.arange(len(order))
    for yi, line in enumerate(order):
        free, mut = float(pivot.loc[line, "free"]), float(pivot.loc[line, "mutation"])
        ax.plot([free, mut], [yi, yi], color=ORANGE if line in {"A549", "SHP-77"} else GREY,
                lw=1.4 if line in {"A549", "SHP-77"} else .8)
        ax.scatter(free, yi, s=20, color=BLUE, zorder=3)
        ax.scatter(mut, yi, s=24, color=ORANGE, zorder=4)
    ax.set_yticks(y); ax.set_yticklabels(order); ax.invert_yaxis(); ax.set_xlabel(label)
    ax.scatter([], [], s=20, color=BLUE, label="Free"); ax.scatter([], [], s=24, color=ORANGE, label="Mutation")
    ax.legend(frameon=False, loc="lower right")
    fig.subplots_adjust(left=.25, right=.97, bottom=.12, top=.98)
    return fig


def plot_f3_transfer(transfer: pd.DataFrame, order: list[str]) -> plt.Figure:
    set_style(7)
    mat = transfer.pivot(index="src", columns="tgt", values="r2_mean_all")
    order = [x for x in order if x in mat.index and x in mat.columns]
    mat = mat.loc[order, order].copy(); np.fill_diagonal(mat.values, np.nan)
    fig, ax = plt.subplots(figsize=(5.0, 4.9))
    im = ax.imshow(mat, cmap="RdBu_r", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=90, fontsize=5)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=5)
    ax.set_xlabel("Target line"); ax.set_ylabel("Source line")
    cbar = fig.colorbar(im, ax=ax, fraction=.046, pad=.04); cbar.set_label("R² mean (all genes)")
    fig.subplots_adjust(left=.20, bottom=.28, right=.84, top=.97)
    return fig


def plot_f4_frequency(freq: pd.DataFrame) -> plt.Figure:
    set_style(7)
    freq = freq.sort_values("rank")
    fig, ax = plt.subplots(figsize=(4.0, 3.1)); x = np.arange(len(freq))
    ax.bar(x, freq.pct_cases, color=GREEN, edgecolor="black", linewidth=.4)
    ax.set_xticks(x); ax.set_xticklabels(freq.symbol, rotation=60, ha="right")
    ax.set_ylabel("% of Cases Affected"); ax.set_ylim(0, max(70, freq.pct_cases.max()*1.12))
    ax.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(bottom=.31, left=.16, right=.97, top=.97)
    return fig


def _km_arrays(df: pd.DataFrame):
    d = df.sort_values("os_time_years"); times = [0.0]; surv = [1.0]; lo = [1.0]; hi = [1.0]
    s = 1.0; var = 0.0
    for t in np.sort(d.os_time_years.unique()):
        at = int((d.os_time_years >= t).sum()); events = int(((d.os_time_years == t) & (d.os_event == 1)).sum())
        if events and at:
            s *= 1-events/at
            if at > events: var += events/(at*(at-events))
            se = s*np.sqrt(var) if var else 0.0
            times.append(float(t)); surv.append(s); lo.append(max(0, s-1.96*se)); hi.append(min(1, s+1.96*se))
    return np.array(times), np.array(surv), np.array(lo), np.array(hi)


def _logrank(groups: list[pd.DataFrame]) -> float:
    event_times = sorted(set(np.concatenate([g.loc[g.os_event == 1, "os_time_years"].to_numpy() for g in groups if len(g)])))
    k = len(groups)
    observed = np.zeros(k); expected_total = np.zeros(k); covariance = np.zeros((k, k))
    for t in event_times:
        risk = np.array([(g.os_time_years >= t).sum() for g in groups], float)
        events = np.array([((g.os_time_years == t) & (g.os_event == 1)).sum() for g in groups], float)
        n, d = risk.sum(), events.sum()
        if n <= 1 or d == 0: continue
        observed += events
        expected_total += risk*d/n
        scale = d*(n-d)/(n*n*(n-1))
        for a in range(k):
            for b in range(k):
                covariance[a, b] += (risk[a]*(n-risk[a]) if a == b else -risk[a]*risk[b])*scale
    diff = (observed-expected_total)[:-1]
    cov = covariance[:-1, :-1]
    if not len(diff) or not np.any(cov): return float("nan")
    chi2 = float(diff @ np.linalg.pinv(cov) @ diff)
    return float(stats.chi2.sf(chi2, max(k-1, 1)))


def plot_km(groups: list[tuple[str, pd.DataFrame, str]], title: str, *, risk: bool = True,
            xlabel: str = "Time to Event (years)") -> tuple[plt.Figure, float]:
    set_style(7)
    p = _logrank([g for _, g, _ in groups])
    if risk:
        fig = plt.figure(figsize=(4.0, 3.7)); gs = fig.add_gridspec(2, 1, height_ratios=[4, 1.15], hspace=.04)
        ax = fig.add_subplot(gs[0]); rt = fig.add_subplot(gs[1], sharex=ax)
    else:
        fig, ax = plt.subplots(figsize=(4.0, 3.5)); rt = None
    max_t = max(float(g.os_time_years.max()) for _, g, _ in groups if len(g)); xmax = max(5, min(20, np.ceil(max_t/5)*5))
    for label, g, color in groups:
        t, s, lo, hi = _km_arrays(g)
        ax.step(t, s, where="post", color=color, lw=1.5, label=f"{label} (N={len(g)})")
        if risk: ax.fill_between(t, lo, hi, step="post", color=color, alpha=.14, linewidth=0)
    ax.set_xlim(0, xmax); ax.set_ylim(0, 1.02); ax.set_ylabel("Probability of Survival" if risk else "Survival Rate")
    ax.set_title(title, loc="left"); ax.legend(frameon=False, fontsize=6, loc="upper right")
    ax.text(.97, .68, f"P = {p:.3g}" if np.isfinite(p) else "P = NA", transform=ax.transAxes, ha="right")
    ax.spines[["top", "right"]].set_visible(False)
    if rt is None:
        ax.set_xlabel(xlabel); fig.subplots_adjust(left=.18, right=.97, top=.90, bottom=.16)
    else:
        ax.tick_params(labelbottom=False); rt.spines[["top", "right", "left"]].set_visible(False); rt.yaxis.set_visible(False)
        ticks = [x for x in [0, 5, 10, 15, 20] if x <= xmax]; rt.set_xticks(ticks); rt.set_xlabel(xlabel)
        rt.text(-.04, .96, "Number at risk", transform=rt.transAxes, ha="right", va="top", fontsize=6)
        for i, (label, g, color) in enumerate(groups):
            y = .72-i*.32; rt.text(-.04, y, label, transform=rt.transAxes, ha="right", va="center", color=color, fontsize=5)
            for tick in ticks:
                rt.text(tick, y, str(int((g.os_time_years >= tick).sum())),
                        transform=blended_transform_factory(rt.transData, rt.transAxes), ha="center", va="center", color=color, fontsize=5)
        fig.subplots_adjust(left=.22, right=.97, top=.90, bottom=.14)
    return fig, p


def plot_f4_drug_km(cases: pd.DataFrame) -> tuple[plt.Figure, float]:
    full = cases[cases.cohort_source == "full_site"]
    groups = [("S1: cisplatin", full[full.cisplatin], BLUE),
              ("S2: carboplatin", full[full.carboplatin], RED),
              ("S3: paclitaxel", full[full.paclitaxel], GREEN)]
    return plot_km(groups, "Therapeutic Agents", risk=False, xlabel="Duration (years)")


FUNCTION_BLOCKS = {
    "Platinum detox / efflux": ["ABCC2", "MT1X", "MT2A"],
    "Stress / ISR coping": ["HSPA1B", "PPP1R15A"],
    "Notch/EMT / stromal plasticity": ["JAG1", "INHBA", "TWIST2", "COL6A3"],
    "RTK-MAPK survival": ["ERBB2", "AREG", "SHC4"],
    "Inflammatory survival": ["IL1R1"],
}


def plot_f4_heatmap(levels: pd.DataFrame) -> plt.Figure:
    set_style(7)
    genes = [g for vals in FUNCTION_BLOCKS.values() for g in vals]
    lines = sorted(levels.line.unique())
    mat = levels.pivot(index="gene_symbol", columns="line", values="log2fc").reindex(index=genes, columns=lines)
    fig, ax = plt.subplots(figsize=(5.0, 3.6)); vmax = max(.8, float(np.nanmax(np.abs(mat.values))))
    im = ax.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes)
    ax.set_xticks(range(len(lines))); ax.set_xticklabels(lines, rotation=45, ha="right", fontsize=5)
    ax.set_title("Cisplatin priority genes x line log2FC")
    cb = fig.colorbar(im, ax=ax, fraction=.046, pad=.04); cb.set_label("log2FC vs DMSO")
    fig.subplots_adjust(left=.20, right=.90, top=.90, bottom=.25)
    return fig


def plot_f4_boxplots(levels: pd.DataFrame, genes=("MT1X", "MT2A", "PPP1R15A", "JAG1", "ABCC2")) -> plt.Figure:
    set_style(6)
    fig, axes = plt.subplots(1, len(genes), figsize=(9.0, 2.6), sharey=False)
    for ax, gene in zip(axes, genes):
        g = levels[(levels.gene_symbol == gene) & (levels.mean_ctrl_log1p > 1e-6)]
        bp = ax.boxplot([g.mean_ctrl_log1p, g.mean_pert_log1p], patch_artist=True, widths=.45, showfliers=False,
                        medianprops={"color":"#111","lw":.9}, boxprops={"lw":.7})
        bp["boxes"][0].set_facecolor("#999999"); bp["boxes"][1].set_facecolor(BLUE)
        ax.set_xticks([1,2]); ax.set_xticklabels(["DMSO","Cisplatin"], rotation=25, ha="right")
        ax.set_title(gene); ax.spines[["top","right"]].set_visible(False)
        if ax is axes[0]: ax.set_ylabel("mean log1p")
    fig.subplots_adjust(left=.07, right=.99, top=.88, bottom=.25, wspace=.38)
    return fig


def plot_f5_umap(coords: pd.DataFrame, field: str, title: str, *, th226: bool = False) -> plt.Figure:
    set_style(7)
    data = coords[coords.patient_id == "TH226"] if th226 else coords
    labels = sorted(data[field].fillna("unknown").astype(str).unique())
    cmap = plt.get_cmap("tab20"); colors = {x: cmap(i/max(len(labels)-1,1)) for i,x in enumerate(labels)}
    fig, ax = plt.subplots(figsize=(4.2, 3.8))
    for label in labels:
        sub = data[data[field].fillna("unknown").astype(str) == label]
        ax.scatter(sub.umap_1, sub.umap_2, s=1.0, color=colors[label], alpha=.72, linewidth=0,
                   rasterized=True, label=label)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2"); ax.set_title(title)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01,.5), markerscale=3, fontsize=5)
    ax.spines[["top","right"]].set_visible(False)
    fig.subplots_adjust(left=.14, right=.73, top=.90, bottom=.14)
    return fig


def plot_f5_bubble(lfc: pd.DataFrame) -> plt.Figure:
    set_style(7)
    mal = lfc[lfc.group == "Malignant"].assign(abs_lfc=lambda d: d.log2fc.abs())
    genes = mal.sort_values("abs_lfc", ascending=False).head(20).gene_symbol.astype(str).tolist()
    cols = [x for x in ["Malignant","Macrophage","Plasma","Mast","Fibroblast","Immune","Stromal"] if x in set(lfc.group)]
    p = lfc[lfc.gene_symbol.isin(genes) & lfc.group.isin(cols)].copy()
    p["pct"] = (p.n_a*p.pct_a + p.n_b*p.pct_b)/(p.n_a+p.n_b).clip(lower=1)
    fig, ax = plt.subplots(figsize=(7.2, 4.8)); vmax=max(1,float(p.log2fc.abs().quantile(.99)))
    for _, r in p.iterrows():
        ax.scatter(cols.index(r.group), genes.index(r.gene_symbol), s=12+128*r.pct,
                   c=r.log2fc, cmap="RdBu_r", vmin=-vmax, vmax=vmax, edgecolor="#333", linewidth=.3)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha="right")
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes); ax.invert_yaxis()
    ax.set_title("TH226 EGFR osi TN->RD - cell-type-specific genes")
    sm=plt.cm.ScalarMappable(cmap="RdBu_r", norm=plt.Normalize(-vmax,vmax)); cb=fig.colorbar(sm, ax=ax, fraction=.035, pad=.03); cb.set_label("log2FC")
    fig.subplots_adjust(left=.16, right=.90, top=.91, bottom=.23)
    return fig


def plot_f5_scatter(pred: pd.DataFrame) -> tuple[plt.Figure, float]:
    set_style(7)
    d=pred.dropna(subset=["pred_log2fc","obs_log2fc_TN_to_RD"]).copy()
    r=float(d[["pred_log2fc","obs_log2fc_TN_to_RD"]].corr().iloc[0,1])
    fig, ax=plt.subplots(figsize=(6.3,3.8)); ax.scatter(d.pred_log2fc,d.obs_log2fc_TN_to_RD,s=8,c="#cccccc",alpha=.35,linewidth=0)
    shared=d.get("in_shared_top100",pd.Series(False,index=d.index)).astype(bool)
    bubble=d.in_bubble_topN.astype(bool)
    ax.scatter(d.loc[shared,"pred_log2fc"],d.loc[shared,"obs_log2fc_TN_to_RD"],s=35,c="#3E5E96",edgecolor="#222",lw=.4,label="Shared top-100")
    ax.scatter(d.loc[bubble,"pred_log2fc"],d.loc[bubble,"obs_log2fc_TN_to_RD"],s=42,c="#F04E37",edgecolor="#222",lw=.4,label="Cell-type panel genes")
    for gene in ["CXXC5","DIAPH3","KIF26B","PCP4","PTN","VCAN","ANKRD1"]:
        q=d[d.gene_symbol==gene]
        if len(q): ax.annotate(gene,(q.pred_log2fc.iloc[0],q.obs_log2fc_TN_to_RD.iloc[0]),fontsize=6,xytext=(4,3),textcoords="offset points")
    ax.axhline(0,color="#aaa",lw=.6); ax.axvline(0,color="#aaa",lw=.6)
    ax.set_xlabel("MADRIX pred log2FC"); ax.set_ylabel("Obs log2FC (TN->RD)")
    ax.set_title(f"TH226 Malignant - pred vs obs (Pearson = {r:.3f})")
    ax.legend(frameon=False,loc="lower right"); fig.subplots_adjust(left=.14,right=.98,top=.90,bottom=.17)
    return fig,r


def plot_f5_survival(cases: pd.DataFrame, gene: str) -> tuple[plt.Figure,float]:
    d=cases[cases.gene_symbol==gene]
    low=d[d.expression_group=="Low"]; high=d[d.expression_group=="High"]
    cutoff=float(d.cutoff_uqfpkm.iloc[0])
    return plot_km([(f"{gene} uqFPKM < {cutoff:.2f}",low,BLUE),(f"{gene} uqFPKM >= {cutoff:.2f}",high,ORANGE)],"Overall Survival",risk=True)
