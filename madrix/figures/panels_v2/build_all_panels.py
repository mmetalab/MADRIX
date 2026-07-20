#!/usr/bin/env python3
"""Build all 29 standalone main-figure panels."""

from __future__ import annotations

import argparse
import importlib
import sys

CPA = __import__("pathlib").Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CPA))

from figures.metrics_contract import CANONICAL, assert_approx
from figures.data_loaders import compute_snapshot_metrics
from figures.panels_v2.panel_registry import PANELS, PANELS_BY_STEM, STEMS
from figures.panels_v2.write_panel_captions import write_captions
from figures.qa_report import write_report

# Register builders: module path from registry provenance
BUILDER_MODULES = {
    ("sec0_architecture", "A"): "figures.panels_v2.sec0.panel_a_data_swimlane",
    ("sec0_architecture", "B"): "figures.panels_v2.sec0.panel_b_model_modules",
    ("sec0_architecture", "C"): "figures.panels_v2.sec0.panel_c_eval_flowchart",
    ("sec1_sciplex_chemistry", "A"): "figures.panels_v2.sec1.panel_a_split_violin",
    ("sec1_sciplex_chemistry", "B"): "figures.panels_v2.sec1.panel_b_moa_rank",
    ("sec1_sciplex_chemistry", "C"): "figures.panels_v2.sec1.panel_c_hdac_dumbbell",
    ("sec1_sciplex_chemistry", "D"): "figures.panels_v2.sec1.panel_d_bubble_screen",
    ("sec1_sciplex_chemistry", "E"): "figures.panels_v2.sec1.panel_e_mean_expression_split",
    ("sec1_sciplex_chemistry", "F"): "figures.panels_v2.sec1.panel_f_molformer_vs_morgan",
    ("sec2_tahoe_genotype", "A"): "figures.panels_v2.sec2.panel_a_dot_strip",
    ("sec2_tahoe_genotype", "B"): "figures.panels_v2.sec2.panel_b_slopegraph",
    ("sec2_tahoe_genotype", "C"): "figures.panels_v2.sec2.panel_c_raincloud",
    ("sec2_tahoe_genotype", "D"): "figures.panels_v2.sec2.panel_d_tertile_win",
    ("sec2_tahoe_genotype", "E"): "figures.panels_v2.sec2.panel_e_perline_summary",
    ("sec2_tahoe_genotype", "F"): "figures.panels_v2.sec2.panel_f_crossline_transfer",
    ("sec3a_maynard_cohort", "A"): "figures.panels_v2.sec3a.panel_a_compartment_umap",
    ("sec3a_maynard_cohort", "B"): "figures.panels_v2.sec3a.panel_b_patient_umap",
    ("sec3a_maynard_cohort", "C"): "figures.panels_v2.sec3a.panel_c_state_umap",
    ("sec3a_maynard_cohort", "D"): "figures.panels_v2.sec3a.panel_d_marker_dotplot",
    ("sec3a_maynard_cohort", "E"): "figures.panels_v2.sec3a.panel_e_program_ridges",
    ("sec3a_maynard_cohort", "F"): "figures.panels_v2.sec3a.panel_f_patient_tx_stack",
    ("sec3b_maynard_lopo", "A"): "figures.panels_v2.sec3b.panel_a_forest_lopo",
    ("sec3b_maynard_lopo", "B"): "figures.panels_v2.sec3b.panel_b_emt_joint",
    ("sec3b_maynard_lopo", "C"): "figures.panels_v2.sec3b.panel_c_state_heatmap",
    ("sec3b_maynard_lopo", "D"): "figures.panels_v2.sec3b.panel_d_th226_lollipop",
    ("sec3c_maynard_driver", "A"): "figures.panels_v2.sec3c.panel_a_tile_support",
    ("sec3c_maynard_driver", "B"): "figures.panels_v2.sec3c.panel_b_driver_match_dots",
    ("sec3c_maynard_driver", "C"): "figures.panels_v2.sec3c.panel_c_program_cluster",
    ("sec3c_maynard_driver", "D"): "figures.panels_v2.sec3c.panel_d_strict_pooled",
}


def parse_args():
    p = argparse.ArgumentParser(description="Build standalone manuscript panels.")
    p.add_argument("--stem", action="append", default=[])
    p.add_argument("--panel", action="append", default=[], help="Panel letter(s), e.g. A")
    p.add_argument("--no-assert", action="store_true")
    p.add_argument("--skip-captions", action="store_true")
    return p.parse_args()


def _assert_panel_metrics(spec, snap: dict) -> None:
    from figures.metrics_contract import assert_int

    for key in spec.metrics:
        if key not in snap:
            continue
        if key == "perline_positive_lines":
            assert_int(key, int(snap[key]), expected=10)
        elif key == "a549_perline_median":
            assert_approx(key, snap[key], expected=0.674, tol=0.01)
        else:
            assert_approx(key, snap[key])


def main() -> None:
    args = parse_args()
    assert_metrics = not args.no_assert
    snap = compute_snapshot_metrics() if assert_metrics else {}
    stems = args.stem or STEMS
    letters = {x.upper() for x in args.panel} if args.panel else None
    built = 0
    for spec in PANELS:
        if spec.stem not in stems:
            continue
        if letters and spec.letter.upper() not in letters:
            continue
        mod_path = BUILDER_MODULES[(spec.stem, spec.letter.upper())]
        mod = importlib.import_module(mod_path)
        if assert_metrics and spec.metrics:
            _assert_panel_metrics(spec, snap)
        mod.build_and_save(assert_metrics=assert_metrics)
        built += 1
        print(f"built {spec.stem} panel {spec.letter}")
    if not args.skip_captions:
        write_captions(stems)
    write_report()
    print(f"panel build complete ({built} panels).")


if __name__ == "__main__":
    main()
