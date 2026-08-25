"""Tahoe-100M metadata helpers: dose parsing and enriched genotype features."""

from __future__ import annotations

import ast
import pathlib
import re
from typing import Iterable

import numpy as np
import pandas as pd

from madrix.scripts.common.paths import REPO_ROOT

ROOT = REPO_ROOT
DRIVERS = [
    "KRAS", "EGFR", "TP53", "STK11", "KEAP1", "NF1", "BRAF", "MET", "ALK", "ROS1",
    "RET", "ERBB2", "PIK3CA", "PTEN", "RB1", "CDKN2A", "CDKN2B", "SMARCA4", "ARID1A",
    "NOTCH1", "FAT1", "NFE2L2", "MYC", "MDM2", "CCND1", "FGFR1", "FGFR3", "SOX2", "TERT", "ATM",
]
MECH_ORDER = ["LoF", "GoF", "unknown"]
VARTYPE_ORDER = ["Deletion", "Missense", "Truncating", "Amplification", "Fusion", "unknown"]


def parse_drugconc_value(raw) -> float:
    """Parse Tahoe `drugname_drugconc` into micromolar concentration."""
    if raw is None or (isinstance(raw, float) and np.isnan(raw)):
        return 0.0
    if isinstance(raw, str):
        text = raw.strip()
        if not text:
            return 0.0
        try:
            raw = ast.literal_eval(text)
        except (SyntaxError, ValueError):
            m = re.search(r"([0-9]*\.?[0-9]+)\s*['\"]?(uM|nM|mM)", text, flags=re.I)
            if not m:
                return 0.0
            val, unit = float(m.group(1)), m.group(2).lower()
            if unit == "nm":
                return val / 1000.0
            if unit == "mm":
                return val * 1000.0
            return val
    if isinstance(raw, (list, tuple)) and raw:
        item = raw[0]
        if isinstance(item, (list, tuple)) and len(item) >= 2:
            val, unit = float(item[1]), str(item[2] if len(item) > 2 else "uM").lower()
            if unit == "nm":
                return val / 1000.0
            if unit == "mm":
                return val * 1000.0
            return val
    return 0.0


def load_sample_dose_table(cache_only: bool = True) -> pd.DataFrame:
    """Return plate+drug -> dose_uM from Tahoe sample metadata."""
    from datasets import load_dataset

    kwargs = {"split": "train"}
    if cache_only:
        kwargs["download_mode"] = "reuse_dataset_if_exists"
    sm = load_dataset("tahoebio/Tahoe-100M", "sample_metadata", **kwargs).to_pandas()
    sm["drug"] = sm["drug"].astype(str).str.strip()
    sm["plate"] = sm["plate"].astype(str).str.strip()
    sm["dose_uM"] = sm["drugname_drugconc"].map(parse_drugconc_value)
    table = (
        sm.groupby(["plate", "drug"], observed=True)["dose_uM"]
        .median()
        .reset_index()
        .rename(columns={"dose_uM": "dose_value"})
    )
    table["log_dose"] = np.log1p(table["dose_value"].astype(float))
    return table


def attach_tahoe_doses(obs: pd.DataFrame, dose_table: pd.DataFrame | None = None) -> pd.DataFrame:
    """Add dose_value/log_dose to an obs frame with plate+drug columns."""
    out = obs.copy()
    out["drug"] = out["drug"].astype(str).str.strip()
    out["plate"] = out["plate"].astype(str).str.strip()
    if dose_table is None:
        dose_table = load_sample_dose_table()
    merged = out.merge(dose_table, on=["plate", "drug"], how="left")
    merged["dose_value"] = merged["dose_value"].fillna(0.0).astype(float)
    merged["log_dose"] = np.log1p(merged["dose_value"])
    return merged


def load_tahoe_cell_line_metadata(cache_only: bool = True) -> pd.DataFrame:
    from datasets import load_dataset

    kwargs = {"split": "train"}
    if cache_only:
        kwargs["download_mode"] = "reuse_dataset_if_exists"
    return load_dataset("tahoebio/Tahoe-100M", "cell_line_metadata", **kwargs).to_pandas()


def build_binary_driver_matrix(lines: Iterable[str], lung_only: bool = True) -> tuple[pd.DataFrame, list[str]]:
    """Baseline 30-driver binary matrix used in the current materializer."""
    clm = load_tahoe_cell_line_metadata()
    if lung_only:
        clm = clm[clm["Organ"] == "Lung"].copy()
    hits = clm[clm["Driver_Gene_Symbol"].isin(DRIVERS)]
    mat = (
        hits.assign(v=1.0)
        .pivot_table(index="cell_name", columns="Driver_Gene_Symbol", values="v", aggfunc="max", fill_value=0.0)
        .reindex(index=sorted(set(lines)), columns=DRIVERS, fill_value=0.0)
        .astype(np.float32)
    )
    return mat, list(DRIVERS)


def build_rich_genotype_matrix(lines: Iterable[str], lung_only: bool = True) -> tuple[pd.DataFrame, list[str]]:
    """Expanded genotype features from Tahoe DepMap-style driver annotations."""
    clm = load_tahoe_cell_line_metadata()
    if lung_only:
        clm = clm[clm["Organ"] == "Lung"].copy()
    clm = clm[clm["cell_name"].isin(lines)].copy()
    feature_names: list[str] = []
    for gene in DRIVERS:
        feature_names.append(f"{gene}_mut")
    for gene in DRIVERS:
        for mech in MECH_ORDER:
            feature_names.append(f"{gene}_mech_{mech}")
    for gene in DRIVERS:
        for vtype in VARTYPE_ORDER:
            feature_names.append(f"{gene}_vartype_{vtype}")

    rows = {}
    for line in sorted(set(lines)):
        vec = np.zeros(len(feature_names), dtype=np.float32)
        sub = clm[clm["cell_name"] == line]
        for _, row in sub.iterrows():
            gene = str(row["Driver_Gene_Symbol"])
            if gene not in DRIVERS:
                continue
            gi = DRIVERS.index(gene)
            vec[gi] = 1.0
            mech = str(row.get("Driver_Mech_InferDM", "unknown") or "unknown")
            if mech not in MECH_ORDER:
                mech = "unknown"
            mi = MECH_ORDER.index(mech)
            vec[len(DRIVERS) + gi * len(MECH_ORDER) + mi] = 1.0
            vtype = str(row.get("Driver_VarType", "unknown") or "unknown")
            if vtype not in VARTYPE_ORDER:
                vtype = "unknown"
            vi = VARTYPE_ORDER.index(vtype)
            base = len(DRIVERS) * (1 + len(MECH_ORDER))
            vec[base + gi * len(VARTYPE_ORDER) + vi] = 1.0
        rows[line] = vec
    mat = pd.DataFrame(rows, index=feature_names).T
    mat.index.name = "cell_name"
    return mat, feature_names


def genotype_matrix_for_lines(
    lines: Iterable[str],
    mode: str = "binary30",
) -> tuple[pd.DataFrame, list[str]]:
    if mode == "binary30":
        return build_binary_driver_matrix(lines)
    if mode in {"tahoe_rich", "rich"}:
        return build_rich_genotype_matrix(lines)
    raise ValueError(f"Unknown genotype mode: {mode}")
