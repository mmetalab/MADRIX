"""Canonical headline metrics and assertion helpers."""

from __future__ import annotations

# Reference values from verify_results_snapshot / RESULTS_VERIFICATION.md
CANONICAL = {
    "sci_plex_ood_logfc_median": 0.5598996621968447,
    "givinostat_10uM_ood_logfc_r2": 0.8616553390034619,
    "pracinostat_10uM_ood_logfc_r2": 0.9629517101870387,
    "dacinostat_10uM_ood_logfc_r2": 0.9333268753437521,
    "ood_effect_magnitude_pearson_r": 0.9668338075594206,
    "tahoe_mutation_win_percent": 58.150684931506845,
    "tahoe_median_delta_r2_logfc": 0.14982132980990748,
    "tahoe_paired_comparisons": 1460,
    "tahoe_model_rows": 2920,
    "transfer_offdiag_logfc_median": -5.4224,
    "lopo_pooled_pearson_deltaX": 0.3731921051141167,
    "pooled_training_pearson_deltaX": 0.15965660432140938,
    "lopo_strict_th226_osimertinib_pearson": 0.4155180896729396,
    "emt_program_pred_obs_r_driver_matched": 0.8246903480878546,
    "th248_respiration_best_pearson": 0.5341964834344761,
    # Populated after run_sciplex_morgan_ablation.py
    "sci_plex_morgan_ood_logfc_median": 0.5355902627268818,
}

DEFAULT_TOL = 0.02


class MetricDriftError(RuntimeError):
    pass


def assert_approx(name: str, actual: float, expected: float | None = None, tol: float = DEFAULT_TOL) -> float:
    expected = CANONICAL[name] if expected is None else expected
    if abs(actual - expected) > tol:
        raise MetricDriftError(f"{name}: expected {expected:.6f}, observed {actual:.6f} (tol={tol})")
    return actual


def assert_int(name: str, actual: int, expected: int | None = None) -> int:
    expected = int(CANONICAL[name]) if expected is None else expected
    if actual != expected:
        raise MetricDriftError(f"{name}: expected {expected}, observed {actual}")
    return actual
