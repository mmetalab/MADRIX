"""Shared helpers for sci-Plex figure plotting."""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_SCREEN = ROOT / "cpa_training" / "results" / "sciplex_ood_screen.csv"


def load_ood_screen(path: pathlib.Path = DEFAULT_SCREEN) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(
            f"Missing {path}. Run: python cpa_training/build_sciplex_ood_screen.py"
        )
    return pd.read_csv(path)


def drug_r2_median(df: pd.DataFrame, drug_substr: str, split: str = "ood") -> float | None:
    sub = df[(df["split"] == split) & (df["drug"].str.contains(drug_substr, case=False, na=False))]
    if sub.empty:
        return None
    return float(sub["r2_mean_lfc_deg"].median())
