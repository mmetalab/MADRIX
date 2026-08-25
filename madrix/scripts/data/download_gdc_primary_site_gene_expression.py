#!/usr/bin/env python3
"""Download compact GDC primary-site gene expression and survival data.

This reproduces the cohort construction used by the GDC correlation plot:
all cases from a primary site are queried for expression, while overall
survival donors are queried from the same primary-site filter.  Cases without
an expression value therefore remain available as a Missing data group.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib

import pandas as pd
import requests

from madrix.scripts.common.paths import REPO_ROOT
from madrix.scripts.data.download_tcga_lung_gene_expression import (
    GDC_API,
    atomic_write_csv,
    atomic_write_json,
    fetch_expression,
    make_session,
    parse_survival_response,
    resolve_gene,
    safe_gene_name,
)


REPO = REPO_ROOT
DEFAULT_OUT = REPO / "datasets" / "tcga_bronchus_lung"
DEFAULT_PRIMARY_SITE = "Bronchus and lung"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gene", default="PTN", help="Exact HGNC gene symbol (default: PTN)")
    parser.add_argument("--primary-site", default=DEFAULT_PRIMARY_SITE)
    parser.add_argument("--out", type=pathlib.Path, default=DEFAULT_OUT)
    parser.add_argument("--refresh", action="store_true", help="Ignore matching cached outputs")
    parser.add_argument("--timeout", type=int, default=120)
    parser.add_argument("--retries", type=int, default=4)
    return parser.parse_args()


def site_slug(primary_site: str) -> str:
    slug = "_".join(primary_site.lower().replace("-", " ").split())
    if not slug or any(not (char.isalnum() or char == "_") for char in slug):
        raise ValueError(f"Primary site cannot be converted to a safe filename: {primary_site!r}")
    return slug


def output_paths(outdir: pathlib.Path, gene: str, primary_site: str) -> dict[str, pathlib.Path]:
    safe_gene = safe_gene_name(gene)
    prefix = f"gdc_{site_slug(primary_site)}_{safe_gene}"
    return {
        "cases": outdir / f"{prefix}_cases.csv",
        "survival": outdir / f"{prefix}_survival.csv",
        "expression": outdir / f"{prefix}_expression_uqfpkm.csv",
        "manifest": outdir / f"{prefix}_download_manifest.json",
    }


def primary_site_filter(primary_site: str) -> dict:
    return {
        "op": "=",
        "content": {"field": "cases.primary_site", "value": primary_site},
    }


def fetch_site_cases(
    session: requests.Session,
    primary_site: str,
    timeout: int = 120,
    page_size: int = 1000,
) -> pd.DataFrame:
    filters = primary_site_filter(primary_site)
    fields = "case_id,submitter_id,project.project_id"
    hits: list[dict] = []
    offset = 0
    total: int | None = None
    while total is None or offset < total:
        response = session.post(
            f"{GDC_API}/cases",
            json={
                "filters": filters,
                "fields": fields,
                "size": page_size,
                "from": offset,
            },
            timeout=timeout,
        )
        response.raise_for_status()
        data = response.json().get("data", {})
        batch = data.get("hits", [])
        total = int(data.get("pagination", {}).get("total", 0))
        hits.extend(batch)
        offset += page_size
        if not batch:
            break
    if total is None or len(hits) != total:
        raise RuntimeError(f"GDC returned {len(hits)} of {total} primary-site cases")
    rows = [
        {
            "case_id": hit.get("case_id") or hit.get("id"),
            "submitter_id": hit.get("submitter_id"),
            "project_id": (hit.get("project") or {}).get("project_id"),
            "primary_site": primary_site,
        }
        for hit in hits
    ]
    frame = pd.DataFrame(
        rows, columns=["case_id", "submitter_id", "project_id", "primary_site"]
    )
    if frame.empty or frame["case_id"].isna().any() or frame["case_id"].duplicated().any():
        raise ValueError("Invalid or empty GDC primary-site case response")
    return frame.sort_values(["project_id", "submitter_id"], na_position="last").reset_index(drop=True)


def fetch_site_survival(
    session: requests.Session,
    primary_site: str,
    cases: pd.DataFrame,
    timeout: int = 120,
) -> pd.DataFrame:
    filters = [primary_site_filter(primary_site)]
    response = session.get(
        f"{GDC_API}/analysis/survival",
        params={"filters": json.dumps(filters, separators=(",", ":"))},
        timeout=timeout,
    )
    response.raise_for_status()
    return parse_survival_response(response.json(), cases)


def cache_matches(
    paths: dict[str, pathlib.Path], gene: str, primary_site: str
) -> bool:
    if not all(path.exists() and path.stat().st_size > 0 for path in paths.values()):
        return False
    try:
        manifest = json.loads(paths["manifest"].read_text())
    except (OSError, json.JSONDecodeError):
        return False
    return (
        manifest.get("gene_symbol") == gene
        and manifest.get("primary_site") == primary_site
    )


def run_download(args: argparse.Namespace) -> dict[str, pathlib.Path]:
    gene = safe_gene_name(args.gene)
    primary_site = str(args.primary_site).strip()
    if not primary_site:
        raise ValueError("Primary site cannot be empty")
    paths = output_paths(args.out, gene, primary_site)
    if not args.refresh and cache_matches(paths, gene, primary_site):
        print(f"Using cached {gene} data for GDC primary site {primary_site!r}")
        return paths

    session = make_session(args.retries)
    gene_id, biotype = resolve_gene(session, gene, timeout=args.timeout)
    print(f"Resolved {gene} -> {gene_id} ({biotype})", flush=True)
    cases = fetch_site_cases(session, primary_site, timeout=args.timeout)
    print(f"Fetched {len(cases)} primary-site cases", flush=True)
    expression = fetch_expression(session, gene, gene_id, cases, timeout=args.timeout)
    print(f"Fetched expression for {len(expression)} cases", flush=True)
    survival = fetch_site_survival(session, primary_site, cases, timeout=args.timeout)
    print(f"Fetched survival for {len(survival)} cases", flush=True)

    expression_ids = set(expression["case_id"])
    survival_ids = set(survival["case_id"])
    project_counts = (
        cases.groupby("project_id", dropna=False)["case_id"].nunique().sort_values(ascending=False)
    )
    manifest = {
        "downloaded_at": dt.datetime.now(dt.timezone.utc).isoformat().replace("+00:00", "Z"),
        "gene_symbol": gene,
        "ensembl_gene_id": gene_id,
        "gene_biotype": biotype,
        "primary_site": primary_site,
        "expression_units": "uqfpkm",
        "n_cases": int(len(cases)),
        "n_expression": int(len(expression)),
        "n_survival": int(len(survival)),
        "n_expression_and_survival": int(len(expression_ids & survival_ids)),
        "n_survival_missing_expression": int(len(survival_ids - expression_ids)),
        "case_counts_by_project": {str(key): int(value) for key, value in project_counts.items()},
        "gdc_api": GDC_API,
        "endpoints": {
            "gene": "/genes",
            "cases": "/cases",
            "expression": "/gene_expression/values",
            "survival": "/analysis/survival",
        },
        "case_filter": primary_site_filter(primary_site),
        "notes": [
            "Cohort matches the GDC primary-site correlation-plot construction.",
            "Expression values are untransformed FPKM-UQ.",
            "Survival donors without gene expression are retained as Missing data.",
            "No per-sample STAR-count files were downloaded.",
        ],
    }
    atomic_write_csv(cases, paths["cases"])
    atomic_write_csv(survival, paths["survival"])
    atomic_write_csv(expression, paths["expression"])
    atomic_write_json(manifest, paths["manifest"])
    print(f"Wrote compact GDC primary-site data to {args.out}")
    return paths


def main() -> None:
    run_download(parse_args())


if __name__ == "__main__":
    main()
