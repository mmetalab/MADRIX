"""Load result tables and compute snapshot metrics for figure QA."""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
RESULTS = ROOT / "madrix" / "results"


def load_metrics() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "metrics.csv")


def load_metrics_top20() -> pd.DataFrame:
    return load_metrics().loc[lambda d: d["n_top"] == 20].copy()


def load_ood_screen() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "sciplex_ood_screen.csv")


def load_perline() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "perline_ood_drug.csv")


def load_transfer_matrix() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "transfer_matrix.csv")


def load_tahoe_cv() -> pd.DataFrame:
    df = pd.read_csv(RESULTS / "tahoe15_fewshot_cv.csv")
    if "target_line" not in df.columns and "test_line" in df.columns:
        df = df.rename(columns={"test_line": "target_line"})
    return df


def paired_tahoe_cv(cv: pd.DataFrame | None = None) -> pd.DataFrame:
    cv = load_tahoe_cv() if cv is None else cv
    pivot = cv.pivot_table(index=["target_line", "drug", "seed"], columns="model", values="r2_lfc")
    paired = pivot.dropna(subset=["free", "mutation"]).copy()
    paired["delta"] = paired["mutation"] - paired["free"]
    return paired.reset_index()


def paired_tahoe_cv_drug_only(cv: pd.DataFrame | None = None) -> pd.DataFrame:
    """Paired comparisons at target_line x drug (median over seeds if present)."""
    cv = load_tahoe_cv() if cv is None else cv
    pivot = cv.pivot_table(index=["target_line", "drug"], columns="model", values="r2_lfc", aggfunc="median")
    paired = pivot.dropna(subset=["free", "mutation"]).copy()
    paired["delta"] = paired["mutation"] - paired["free"]
    return paired.reset_index()


def load_lopo_bio() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "tissue_maynard_lopo" / "lopo_biological_gene_programs.csv")


def load_lopo_state() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "tissue_maynard_lopo" / "lopo_state_validation.csv")


def load_lopo_summary() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "tissue_maynard_lopo" / "lopo_cv_summary.csv")


def load_v2_predictions() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "tissue_maynard_v2" / "celltype_driver_predictions.csv")


def load_v2_support() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "tissue_maynard_v2" / "celltype_driver_support.csv")


def load_v2_validation() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "tissue_maynard_v2" / "celltype_driver_observed_validation.csv")


def load_morgan_metrics_top20() -> pd.DataFrame:
    path = RESULTS / "sciplex_morgan_metrics.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path).loc[lambda d: d["n_top"] == 20].copy()


def compute_snapshot_metrics() -> dict[str, float | int]:
    metrics = load_metrics()
    ood20 = metrics[(metrics["split"] == "ood") & (metrics["n_top"] == 20)]
    giv = ood20[(ood20["drug"] == "Givinostat (ITF2357)") & (ood20["dose"] == 10000)]
    prac = ood20[(ood20["drug"] == "Pracinostat (SB939)") & (ood20["dose"] == 10000)]
    dac = ood20[(ood20["drug"] == "Dacinostat (LAQ824)") & (ood20["dose"] == 10000)]
    screen = load_ood_screen()
    cv = load_tahoe_cv()
    paired = paired_tahoe_cv(cv)
    delta = paired["delta"]
    perline = load_perline()
    perline_med = perline.groupby("line", observed=True)["r2_lfc"].median()
    transfer = load_transfer_matrix()
    offdiag = transfer[transfer["src"] != transfer["tgt"]]["r2_lfc"]
    lopo = load_lopo_bio()
    pooled = lopo[lopo["validation_scope"] == "pooled_driver_state_class"]
    matched = lopo[lopo["driver_matched_drug"] == True]
    pooled_v2 = load_v2_validation()
    pooled_v2 = pooled_v2[pooled_v2["validation_scope"] == "pooled_driver_state_class"]
    th226 = pd.read_csv(RESULTS / "tissue_maynard_lopo" / "fold_TH226" / "observed_validation.csv")
    strict = th226[th226["validation_scope"] == "strict_patient_state_drug"]
    state = load_lopo_state()
    resp = state[(state["holdout_patient"] == "TH248") & (state["cell_state_clean"] == "Respiration")]
    out = {
        "sci_plex_ood_logfc_median": float(ood20["r2_mean_lfc_deg"].median()),
        "givinostat_10uM_ood_logfc_r2": float(giv["r2_mean_lfc_deg"].iloc[0]),
        "pracinostat_10uM_ood_logfc_r2": float(prac["r2_mean_lfc_deg"].iloc[0]),
        "dacinostat_10uM_ood_logfc_r2": float(dac["r2_mean_lfc_deg"].iloc[0]),
        "ood_effect_magnitude_pearson_r": float(screen["true_mag"].corr(screen["pred_mag"])),
        "tahoe_model_rows": int(len(cv)),
        "tahoe_paired_comparisons": int(len(paired)),
        "tahoe_mutation_win_percent": float(100 * (delta > 0).mean()),
        "tahoe_median_delta_r2_logfc": float(delta.median()),
        "perline_positive_lines": int((perline_med > 0).sum()),
        "perline_evaluable_lines": int(len(perline_med)),
        "a549_perline_median": float(perline_med.loc["A549"]) if "A549" in perline_med.index else float("nan"),
        "transfer_offdiag_logfc_median": float(offdiag.median()),
        "lopo_pooled_pearson_deltaX": float(pooled["pearson_delta"].median()),
        "pooled_training_pearson_deltaX": float(pooled_v2["pearson_delta"].median()),
        "lopo_strict_th226_osimertinib_pearson": float(strict["pearson_delta"].iloc[0]),
        "emt_program_pred_obs_r_driver_matched": float(matched["pred_prog_EMT"].corr(matched["obs_prog_EMT"])),
        "th248_respiration_best_pearson": float(resp["pearson_delta"].max()),
    }
    morgan_summary = RESULTS / "sciplex_morgan_summary.csv"
    if morgan_summary.exists():
        out["sci_plex_morgan_ood_logfc_median"] = float(pd.read_csv(morgan_summary)["ood_median_r2_logfc"].iloc[0])
    return out
