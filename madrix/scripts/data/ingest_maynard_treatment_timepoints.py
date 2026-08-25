#!/usr/bin/env python3
"""Ingest Maynard Cell 2020 Table S1 TN/RD/PD sample timepoints (mmc1.xlsx)."""

from __future__ import annotations

import argparse
import json
import pathlib
import urllib.request

import openpyxl
import pandas as pd

from madrix.scripts.common.paths import DATA_QC_OUTPUT, REPO_ROOT

ROOT = REPO_ROOT
DEFAULT_SUPP_DIR = ROOT / "datasets" / "tissue_maynard" / "supplements"
DEFAULT_MMC1 = DEFAULT_SUPP_DIR / "S0092867420308825_mmc1.xlsx"
DEFAULT_SAMPLES = (
    ROOT / "datasets" / "tissue_maynard" / "raw" / "Meta-data_Maynard2020_Lung" / "Samples.csv"
)
DEFAULT_OUT = DATA_QC_OUTPUT / "maynard_treatment_timepoints"

MMC1_URL = "https://ars.els-cdn.com/content/image/1-s2.0-S0092867420308825-mmc1.xlsx"
SHEET = "1. Sample Clincal Demographics"
TIMEPOINT_COL = "Treatement Timepoint"  # paper typo


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mmc1", type=pathlib.Path, default=DEFAULT_MMC1)
    p.add_argument("--samples", type=pathlib.Path, default=DEFAULT_SAMPLES)
    p.add_argument("--outdir", type=pathlib.Path, default=DEFAULT_OUT)
    p.add_argument("--force-download", action="store_true")
    return p.parse_args()


def ensure_mmc1(path: pathlib.Path, force: bool) -> pathlib.Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and not force:
        return path
    # Prefer a local cache from a prior curl (Elsevier often 403s bare urllib).
    cache = pathlib.Path("/tmp/maynard_supp/mmc1.xlsx")
    if cache.exists() and not force:
        print(f"Copying cached {cache} → {path}", flush=True)
        path.write_bytes(cache.read_bytes())
        return path
    print(f"Downloading {MMC1_URL} → {path}", flush=True)
    req = urllib.request.Request(
        MMC1_URL,
        headers={"User-Agent": "Mozilla/5.0 (compatible; MADRIX/1.0; research)"},
    )
    with urllib.request.urlopen(req, timeout=120) as resp:
        path.write_bytes(resp.read())
    return path


def read_table_s1(path: pathlib.Path) -> pd.DataFrame:
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    if SHEET not in wb.sheetnames:
        raise KeyError(f"sheet {SHEET!r} not in {path.name}: {wb.sheetnames}")
    ws = wb[SHEET]
    rows = list(ws.iter_rows(values_only=True))
    header = [str(x).strip() if x is not None else "" for x in rows[0]]
    records = []
    for row in rows[1:]:
        if row[0] is None:
            continue
        d = {h: v for h, v in zip(header, row) if h}
        records.append(d)
    df = pd.DataFrame(records)
    need = {"Sample Name", "Patient ID", TIMEPOINT_COL}
    missing = need - set(df.columns)
    if missing:
        raise KeyError(f"missing columns in Table S1: {sorted(missing)}")
    out = pd.DataFrame(
        {
            "sample_id": df["Sample Name"].astype(str).str.strip(),
            "patient_id": df["Patient ID"].astype(str).str.strip(),
            "treatment_timepoint": df[TIMEPOINT_COL].astype(str).str.strip().str.upper(),
            "treatment": df.get("Treatment", pd.Series([None] * len(df))).astype(str),
            "driver": df.get("Oncogenic Driver Mutation", pd.Series([None] * len(df))).astype(str),
            "days_on_rx": pd.to_numeric(
                df.get("Treatment start to tissue acquisition (days)", pd.Series([None] * len(df))),
                errors="coerce",
            ),
            "biopsy_site": df.get("Biopsy Site", pd.Series([None] * len(df))).astype(str),
            "primary_metastatic": df.get("Primary/Metastatic", pd.Series([None] * len(df))).astype(str),
        }
    )
    out["treatment"] = out["treatment"].replace({"None": "", "nan": ""})
    out["driver"] = out["driver"].replace({"None": "", "nan": ""})
    out.loc[~out["treatment_timepoint"].isin(["TN", "RD", "PD"]), "treatment_timepoint"] = "unknown"
    return out


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    mmc1 = ensure_mmc1(args.mmc1, args.force_download)
    table = read_table_s1(mmc1)
    out_csv = args.outdir / "maynard_sample_treatment_timepoint.csv"
    table.to_csv(out_csv, index=False)

    samples = pd.read_csv(args.samples) if args.samples.exists() else pd.DataFrame()
    lt_paper = set(table.loc[table["sample_id"].str.startswith("LT_S"), "sample_id"])
    lt_3ca = set(samples["sample"].astype(str)) if not samples.empty else set()
    overlap = sorted(lt_paper & lt_3ca)
    only_paper = sorted(lt_paper - lt_3ca)
    only_3ca = sorted(lt_3ca - lt_paper)

    n_cells_by_tp: dict[str, int] = {}
    if not samples.empty and "n_cells" in samples.columns:
        m = samples.merge(
            table[["sample_id", "treatment_timepoint"]],
            left_on="sample",
            right_on="sample_id",
            how="left",
        )
        n_cells_by_tp = {
            str(k): int(v)
            for k, v in m.groupby("treatment_timepoint", dropna=False)["n_cells"].sum().items()
        }

    qc = {
        "source_url": MMC1_URL,
        "mmc1_path": str(mmc1),
        "sheet": SHEET,
        "timepoint_column": TIMEPOINT_COL,
        "n_samples_table_s1": int(len(table)),
        "sample_counts_by_timepoint": table["treatment_timepoint"].value_counts().to_dict(),
        "lt_s_in_table_s1": int(len(lt_paper)),
        "lt_s_in_3ca": int(len(lt_3ca)),
        "lt_s_overlap": int(len(overlap)),
        "lt_s_only_in_table_s1": only_paper,
        "lt_s_only_in_3ca": only_3ca,
        "n_cells_by_timepoint_3ca": n_cells_by_tp,
        "note": (
            "Paper-faithful TN/RD/PD from Cell 2020 Table S1. "
            "3CA treated_naive→TX collapses RD+PD."
        ),
        "coords_csv": str(out_csv),
    }
    qc_path = args.outdir / "maynard_sample_treatment_timepoint_qc.json"
    qc_path.write_text(json.dumps(qc, indent=2) + "\n")
    print(f"wrote {out_csv} n={len(table)}", flush=True)
    print(f"wrote {qc_path}", flush=True)
    print(f"timepoints: {qc['sample_counts_by_timepoint']}", flush=True)
    print(f"LT_S overlap with 3CA: {len(overlap)}/{len(lt_3ca)}", flush=True)


if __name__ == "__main__":
    main()
