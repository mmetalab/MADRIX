#!/usr/bin/env python3
"""Download compact TCGA lung gene-expression and overall-survival tables.

The workflow uses GDC case-level analysis APIs.  It intentionally does not
download the per-sample STAR-count files: only the requested gene's FPKM-UQ
values and portal-aligned survival donor data are retained.
"""

from __future__ import annotations

import argparse
import datetime as dt
import io
import json
import os
import pathlib
import re
import tempfile
from typing import Any, Iterable

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


from madrix.scripts.common.paths import REPO_ROOT

REPO = REPO_ROOT
DEFAULT_OUT = REPO / "datasets" / "tcga_bronchus_lung"
DEFAULT_PROJECTS = ("TCGA-LUAD", "TCGA-LUSC")
GDC_API = "https://api.gdc.cancer.gov"
USER_AGENT = "MADRIX-tcga-lung-gene-expression/1.0"
SAFE_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gene", default="PTN", help="Exact HGNC gene symbol (default: PTN)")
    parser.add_argument(
        "--projects",
        nargs="+",
        default=list(DEFAULT_PROJECTS),
        help="GDC project IDs (default: TCGA-LUAD TCGA-LUSC)",
    )
    parser.add_argument("--out", type=pathlib.Path, default=DEFAULT_OUT)
    parser.add_argument("--refresh", action="store_true", help="Ignore matching cached outputs")
    parser.add_argument("--timeout", type=int, default=120)
    parser.add_argument("--retries", type=int, default=4)
    return parser.parse_args()


def safe_gene_name(gene: str) -> str:
    if not SAFE_NAME.fullmatch(gene):
        raise ValueError(f"Invalid gene symbol for a filename: {gene!r}")
    return gene


def output_paths(outdir: pathlib.Path, gene: str) -> dict[str, pathlib.Path]:
    safe = safe_gene_name(gene)
    return {
        "cases": outdir / f"tcga_lung_{safe}_cases.csv",
        "survival": outdir / f"tcga_lung_{safe}_survival_gdc.csv",
        "expression": outdir / f"gene_expression_{safe}_uqfpkm.csv",
        "manifest": outdir / f"gene_expression_{safe}_download_manifest.json",
    }


def make_session(retries: int = 4) -> requests.Session:
    retry = Retry(
        total=retries,
        connect=retries,
        read=retries,
        backoff_factor=0.8,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset({"GET", "POST"}),
        respect_retry_after_header=True,
    )
    adapter = HTTPAdapter(max_retries=retry)
    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})
    session.mount("https://", adapter)
    return session


def atomic_write_csv(frame: pd.DataFrame, path: pathlib.Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".tmp", prefix=f".{path.name}.", dir=path.parent, delete=False
    ) as handle:
        tmp = pathlib.Path(handle.name)
        frame.to_csv(handle, index=False)
    os.replace(tmp, path)
    path.chmod(0o644)


def atomic_write_json(payload: dict[str, Any], path: pathlib.Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".tmp", prefix=f".{path.name}.", dir=path.parent, delete=False
    ) as handle:
        tmp = pathlib.Path(handle.name)
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    os.replace(tmp, path)
    path.chmod(0o644)


def resolve_gene(
    session: requests.Session, gene: str, timeout: int = 120
) -> tuple[str, str]:
    """Resolve an exact symbol and require a protein-coding GDC gene."""
    payload = {
        "filters": {"op": "=", "content": {"field": "genes.symbol", "value": gene}},
        "fields": "gene_id,symbol,biotype",
        "size": 10,
    }
    response = session.post(f"{GDC_API}/genes", json=payload, timeout=timeout)
    response.raise_for_status()
    hits = response.json().get("data", {}).get("hits", [])
    exact = [hit for hit in hits if hit.get("symbol") == gene]
    if not exact:
        raise ValueError(f"Gene symbol {gene!r} was not found exactly in GDC")
    if len(exact) != 1:
        raise ValueError(f"Gene symbol {gene!r} resolved to {len(exact)} GDC records")
    hit = exact[0]
    biotype = str(hit.get("biotype") or "")
    if biotype != "protein_coding":
        raise ValueError(
            f"Gene {gene!r} has GDC biotype {biotype or 'unknown'!r}; "
            "the gene-expression values API supports protein-coding genes"
        )
    gene_id = str(hit.get("gene_id") or hit.get("id") or "")
    if not gene_id:
        raise ValueError(f"GDC did not return an Ensembl ID for {gene!r}")
    return gene_id, biotype


def _project_filter(projects: Iterable[str]) -> dict[str, Any]:
    return {
        "op": "in",
        "content": {"field": "cases.project.project_id", "value": list(projects)},
    }


def fetch_cases(
    session: requests.Session, projects: list[str], timeout: int = 120
) -> pd.DataFrame:
    payload = {
        "filters": _project_filter(projects),
        "fields": "case_id,submitter_id,project.project_id",
        "size": 2000,
    }
    response = session.post(f"{GDC_API}/cases", json=payload, timeout=timeout)
    response.raise_for_status()
    data = response.json().get("data", {})
    total = int(data.get("pagination", {}).get("total", 0))
    hits = data.get("hits", [])
    if total > len(hits):
        raise RuntimeError(f"GDC returned only {len(hits)} of {total} requested cases")
    rows = [
        {
            "case_id": hit.get("case_id") or hit.get("id"),
            "submitter_id": hit.get("submitter_id"),
            "project_id": (hit.get("project") or {}).get("project_id"),
        }
        for hit in hits
    ]
    frame = pd.DataFrame(rows, columns=["case_id", "submitter_id", "project_id"])
    if frame.empty:
        raise ValueError(f"No GDC cases found for projects {projects}")
    if frame["case_id"].isna().any() or frame["case_id"].duplicated().any():
        raise ValueError("GDC case response contains missing or duplicated case IDs")
    return frame.sort_values(["project_id", "submitter_id"]).reset_index(drop=True)


def parse_expression_tsv(
    text: str,
    *,
    gene: str,
    gene_id: str,
    cases: pd.DataFrame,
) -> pd.DataFrame:
    try:
        wide = pd.read_csv(io.StringIO(text), sep="\t")
    except Exception as exc:  # pandas supplies the useful parser detail
        raise ValueError("Malformed TSV returned by GDC gene-expression endpoint") from exc
    if "gene_id" not in wide.columns:
        raise ValueError("GDC gene-expression TSV is missing the gene_id column")
    rows = wide.loc[wide["gene_id"].astype(str) == gene_id]
    if len(rows) != 1:
        raise ValueError(f"Expected one expression row for {gene_id}; received {len(rows)}")
    values = rows.drop(columns="gene_id").T.reset_index()
    values.columns = ["case_id", "uqfpkm"]
    values["uqfpkm"] = pd.to_numeric(values["uqfpkm"], errors="coerce")
    if values["uqfpkm"].isna().any():
        bad = int(values["uqfpkm"].isna().sum())
        raise ValueError(f"GDC returned {bad} non-numeric FPKM-UQ values for {gene}")
    if (values["uqfpkm"] < 0).any():
        raise ValueError(f"GDC returned negative FPKM-UQ values for {gene}")

    metadata = cases.set_index("case_id")[["submitter_id", "project_id"]]
    unknown = sorted(set(values["case_id"]) - set(metadata.index))
    if unknown:
        raise ValueError(f"Expression response contains {len(unknown)} unknown case IDs")
    values = values.join(metadata, on="case_id")
    values.insert(3, "gene_symbol", gene)
    values.insert(4, "ensembl_gene_id", gene_id)
    return values[
        ["case_id", "submitter_id", "project_id", "gene_symbol", "ensembl_gene_id", "uqfpkm"]
    ].sort_values(["project_id", "submitter_id"]).reset_index(drop=True)


def fetch_expression(
    session: requests.Session,
    gene: str,
    gene_id: str,
    cases: pd.DataFrame,
    timeout: int = 120,
) -> pd.DataFrame:
    response = session.post(
        f"{GDC_API}/gene_expression/values",
        json={
            "case_ids": cases["case_id"].astype(str).tolist(),
            "gene_ids": [gene_id],
            "tsv_units": "uqfpkm",
            "format": "tsv",
        },
        headers={"Accept": "text/tab-separated-values"},
        timeout=timeout,
    )
    response.raise_for_status()
    return parse_expression_tsv(response.text, gene=gene, gene_id=gene_id, cases=cases)


def parse_survival_response(payload: dict[str, Any], cases: pd.DataFrame) -> pd.DataFrame:
    results = payload.get("results", [])
    if len(results) != 1:
        raise ValueError(f"Expected one combined GDC survival result; received {len(results)}")
    donors = results[0].get("donors", [])
    rows = []
    known = set(cases["case_id"].astype(str))
    for donor in donors:
        case_id = str(donor.get("id") or "")
        if case_id not in known:
            raise ValueError(f"Survival response contains unknown case ID {case_id!r}")
        time = pd.to_numeric(donor.get("time"), errors="coerce")
        censored = donor.get("censored")
        if pd.isna(time) or float(time) < 0 or not isinstance(censored, bool):
            raise ValueError(f"Invalid survival donor record for case {case_id}")
        rows.append(
            {
                "case_id": case_id,
                "submitter_id": donor.get("submitter_id"),
                "project_id": donor.get("project_id"),
                "os_time_days": float(time),
                "os_time_years": float(time) / 365.25,
                "os_event": int(not censored),
                "censored": censored,
                "gdc_survival_estimate": donor.get("survivalEstimate"),
            }
        )
    frame = pd.DataFrame(
        rows,
        columns=[
            "case_id",
            "submitter_id",
            "project_id",
            "os_time_days",
            "os_time_years",
            "os_event",
            "censored",
            "gdc_survival_estimate",
        ],
    )
    if frame.empty:
        raise ValueError("GDC returned no survival donors for the requested projects")
    if frame["case_id"].duplicated().any():
        raise ValueError("GDC survival response contains duplicated case IDs")
    return frame.sort_values(["project_id", "submitter_id"]).reset_index(drop=True)


def fetch_survival(
    session: requests.Session,
    projects: list[str],
    cases: pd.DataFrame,
    timeout: int = 120,
) -> pd.DataFrame:
    filters = [_project_filter(projects)]
    response = session.get(
        f"{GDC_API}/analysis/survival",
        params={"filters": json.dumps(filters, separators=(",", ":"))},
        timeout=timeout,
    )
    response.raise_for_status()
    return parse_survival_response(response.json(), cases)


def cache_matches(paths: dict[str, pathlib.Path], gene: str, projects: list[str]) -> bool:
    if not all(path.exists() and path.stat().st_size > 0 for path in paths.values()):
        return False
    try:
        manifest = json.loads(paths["manifest"].read_text())
    except (OSError, json.JSONDecodeError):
        return False
    return manifest.get("gene_symbol") == gene and manifest.get("projects") == projects


def run_download(args: argparse.Namespace) -> dict[str, pathlib.Path]:
    gene = safe_gene_name(args.gene)
    projects = list(dict.fromkeys(args.projects))
    if not projects:
        raise ValueError("At least one project is required")
    paths = output_paths(args.out, gene)
    if not args.refresh and cache_matches(paths, gene, projects):
        print(f"Using cached {gene} TCGA lung expression/survival tables in {args.out}")
        return paths

    session = make_session(args.retries)
    gene_id, biotype = resolve_gene(session, gene, timeout=args.timeout)
    print(f"Resolved {gene} -> {gene_id} ({biotype})", flush=True)
    cases = fetch_cases(session, projects, timeout=args.timeout)
    print(f"Fetched {len(cases)} cases", flush=True)
    expression = fetch_expression(session, gene, gene_id, cases, timeout=args.timeout)
    print(f"Fetched expression for {len(expression)} cases", flush=True)
    survival = fetch_survival(session, projects, cases, timeout=args.timeout)
    print(f"Fetched survival for {len(survival)} cases", flush=True)

    expression_ids = set(expression["case_id"])
    survival_ids = set(survival["case_id"])
    counts_by_project: dict[str, dict[str, int]] = {}
    for project in projects:
        project_cases = set(cases.loc[cases["project_id"] == project, "case_id"])
        counts_by_project[project] = {
            "n_cases": len(project_cases),
            "n_expression": len(project_cases & expression_ids),
            "n_survival": len(project_cases & survival_ids),
            "n_expression_and_survival": len(project_cases & expression_ids & survival_ids),
            "n_survival_missing_expression": len((project_cases & survival_ids) - expression_ids),
        }
    manifest = {
        "downloaded_at": dt.datetime.now(dt.timezone.utc).isoformat().replace("+00:00", "Z"),
        "gene_symbol": gene,
        "ensembl_gene_id": gene_id,
        "gene_biotype": biotype,
        "projects": projects,
        "expression_units": "uqfpkm",
        "n_cases": int(len(cases)),
        "n_expression": int(len(expression)),
        "n_survival": int(len(survival)),
        "n_expression_and_survival": int(len(expression_ids & survival_ids)),
        "n_survival_missing_expression": int(len(survival_ids - expression_ids)),
        "counts_by_project": counts_by_project,
        "gdc_api": GDC_API,
        "endpoints": {
            "gene": "/genes",
            "cases": "/cases",
            "expression": "/gene_expression/values",
            "survival": "/analysis/survival",
        },
        "case_filter": _project_filter(projects),
        "notes": [
            "Open-access case-level GDC analysis APIs only; no STAR-count files downloaded.",
            "Survival time/event values come from the GDC analysis/survival endpoint.",
            "Expression values are untransformed FPKM-UQ.",
        ],
    }

    atomic_write_csv(cases, paths["cases"])
    atomic_write_csv(survival, paths["survival"])
    atomic_write_csv(expression, paths["expression"])
    atomic_write_json(manifest, paths["manifest"])
    print(f"Wrote compact {gene} data and manifest to {args.out}")
    return paths


def main() -> None:
    run_download(parse_args())


if __name__ == "__main__":
    main()
