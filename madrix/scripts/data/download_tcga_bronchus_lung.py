#!/usr/bin/env python3
"""Download open-access GDC Bronchus-and-lung mutation cohort (exploration).

Default scope = all programs with open Masked Somatic Mutation MAFs at
primary site Bronchus and lung (~1,471 cases; matches GDC Cohort Level MAF).
Portal Mutation Frequency (~1,614) can include additional cases without open MAF.

Writes tidy tables under datasets/tcga_bronchus_lung/:
  cases.csv, clinical_survival.csv, clinical_drugs.csv,
  clinical_survival_full_site.csv, clinical_drugs_full_site.csv,
  mutations_maf_tidy.csv, DOWNLOAD_MANIFEST.json

Open data only (no controlled BAM/FASTQ). Network required.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import gzip
import json
import pathlib
import time

import pandas as pd
import requests

from madrix.scripts.common.paths import REPO_ROOT

ROOT = REPO_ROOT
DEFAULT_OUT = ROOT / "datasets" / "tcga_bronchus_lung"
GDC = "https://api.gdc.cancer.gov"
PRIMARY_SITE = "Bronchus and lung"
TCGA_ONLY_PROJECTS = ["TCGA-LUAD", "TCGA-LUSC"]
USER_AGENT = "MADRIX-tcga-bronchus-lung-explore/1.0"

# Variant classes kept for gene-frequency / TP53 status (nonsilent-ish coding).
NONSILENT = {
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "In_Frame_Del",
    "In_Frame_Ins",
    "Splice_Site",
    "Translation_Start_Site",
    "Nonstop_Mutation",
    "De_novo_Start_OutOfFrame",
    "De_novo_Start_InFrame",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=pathlib.Path, default=DEFAULT_OUT)
    p.add_argument(
        "--scope",
        choices=("open_mutation", "tcga_only"),
        default="open_mutation",
        help="open_mutation=all programs with open ensemble MAF (~1471); tcga_only=LUAD+LUSC",
    )
    p.add_argument("--max-maf-files", type=int, default=0, help="0 = all open ensemble MAFs")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--force", action="store_true", help="redownload raw MAFs")
    p.add_argument("--skip-maf", action="store_true", help="clinical tables only")
    p.add_argument("--timeout", type=int, default=120)
    return p.parse_args()


def session() -> requests.Session:
    s = requests.Session()
    s.headers.update({"User-Agent": USER_AGENT, "Content-Type": "application/json"})
    return s


def primary_site_filters() -> dict:
    """All programs at Bronchus and lung (~5,475); clinical only (no MAF filter)."""
    return {"op": "=", "content": {"field": "cases.primary_site", "value": PRIMARY_SITE}}


def case_filters(scope: str) -> dict:
    content = [
        {"op": "=", "content": {"field": "cases.primary_site", "value": PRIMARY_SITE}},
        {"op": "=", "content": {"field": "files.data_type", "value": "Masked Somatic Mutation"}},
        {"op": "=", "content": {"field": "files.access", "value": "open"}},
    ]
    if scope == "tcga_only":
        content.append(
            {"op": "in", "content": {"field": "cases.project.project_id", "value": TCGA_ONLY_PROJECTS}}
        )
    return {"op": "and", "content": content}


def maf_file_filters(scope: str) -> dict:
    content = [
        {"op": "=", "content": {"field": "cases.primary_site", "value": PRIMARY_SITE}},
        {"op": "=", "content": {"field": "files.access", "value": "open"}},
        {"op": "=", "content": {"field": "files.data_format", "value": "maf"}},
        {"op": "=", "content": {"field": "files.data_type", "value": "Masked Somatic Mutation"}},
        {
            "op": "=",
            "content": {
                "field": "analysis.workflow_type",
                "value": "Aliquot Ensemble Somatic Variant Merging and Masking",
            },
        },
    ]
    if scope == "tcga_only":
        content.append(
            {"op": "in", "content": {"field": "cases.project.project_id", "value": TCGA_ONLY_PROJECTS}}
        )
    return {"op": "and", "content": content}

def paginate(endpoint: str, payload: dict, timeout: int, sess: requests.Session) -> list[dict]:
    hits: list[dict] = []
    size = int(payload.get("size", 100))
    from_ = 0
    total = None
    while total is None or from_ < total:
        body = dict(payload)
        body["size"] = size
        body["from"] = from_
        r = sess.post(f"{GDC}/{endpoint}", json=body, timeout=timeout)
        r.raise_for_status()
        data = r.json()["data"]
        batch = data.get("hits") or []
        hits.extend(batch)
        total = int(data["pagination"]["total"])
        from_ += size
        if not batch:
            break
    return hits


def first_num(*vals) -> float | None:
    for v in vals:
        if v is None or (isinstance(v, float) and pd.isna(v)):
            continue
        try:
            return float(v)
        except (TypeError, ValueError):
            continue
    return None


def fetch_cases(
    sess: requests.Session,
    timeout: int,
    filters: dict,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    fields = [
        "case_id",
        "submitter_id",
        "primary_site",
        "disease_type",
        "project.project_id",
        "project.program.name",
        "demographic.vital_status",
        "demographic.days_to_death",
        "demographic.days_to_last_follow_up",
        "demographic.gender",
        "demographic.race",
        "diagnoses.vital_status",
        "diagnoses.days_to_death",
        "diagnoses.days_to_last_follow_up",
        "diagnoses.ajcc_pathologic_stage",
        "diagnoses.treatments.treatment_type",
        "diagnoses.treatments.therapeutic_agents",
        "diagnoses.treatments.treatment_or_therapy",
    ]
    hits = paginate(
        "cases",
        {"filters": filters, "fields": ",".join(fields), "size": 100},
        timeout,
        sess,
    )
    case_rows = []
    surv_rows = []
    drug_rows = []
    for h in hits:
        submitter = h.get("submitter_id")
        project = (h.get("project") or {}).get("project_id")
        program = (h.get("project") or {}).get("program", {})
        if isinstance(program, dict):
            program_name = program.get("name")
        else:
            program_name = None
        dem = h.get("demographic") or {}
        diags = h.get("diagnoses") or []
        d0 = diags[0] if diags else {}
        # OS / stage may live on a non-first diagnosis entry (common with multi-diagnosis cases).
        vital = dem.get("vital_status") or next(
            (d.get("vital_status") for d in diags if d.get("vital_status")), None
        )
        days_death = first_num(dem.get("days_to_death"), *[d.get("days_to_death") for d in diags])
        days_follow = first_num(
            dem.get("days_to_last_follow_up"),
            *[d.get("days_to_last_follow_up") for d in diags],
        )
        stage = next(
            (d.get("ajcc_pathologic_stage") for d in diags if d.get("ajcc_pathologic_stage")),
            None,
        )
        if vital and str(vital).lower() == "dead" and days_death is not None:
            os_time = days_death
            os_event = 1
        elif days_follow is not None:
            os_time = days_follow
            os_event = 0
        elif days_death is not None:
            os_time = days_death
            os_event = 1 if vital and str(vital).lower() == "dead" else 0
        else:
            os_time = None
            os_event = None
        case_rows.append(
            {
                "case_id": h.get("case_id") or h.get("id"),
                "submitter_id": submitter,
                "project_id": project,
                "program_name": program_name,
                "primary_site": h.get("primary_site"),
                "disease_type": h.get("disease_type"),
                "gender": dem.get("gender"),
                "race": dem.get("race"),
                "ajcc_pathologic_stage": stage,
            }
        )
        surv_rows.append(
            {
                "submitter_id": submitter,
                "case_id": h.get("case_id") or h.get("id"),
                "project_id": project,
                "vital_status": vital,
                "days_to_death": days_death,
                "days_to_last_follow_up": days_follow,
                "os_time_days": os_time,
                "os_event": os_event,
                "os_time_years": (os_time / 365.25) if os_time is not None else None,
            }
        )
        for d in diags:
            for t in d.get("treatments") or []:
                agent = t.get("therapeutic_agents")
                if not agent:
                    continue
                drug_rows.append(
                    {
                        "submitter_id": submitter,
                        "case_id": h.get("case_id") or h.get("id"),
                        "project_id": project,
                        "therapeutic_agents": str(agent),
                        "therapeutic_agents_norm": str(agent).strip().lower(),
                        "treatment_type": t.get("treatment_type"),
                        "treatment_or_therapy": t.get("treatment_or_therapy"),
                    }
                )
    return (
        pd.DataFrame(case_rows).drop_duplicates("submitter_id"),
        pd.DataFrame(surv_rows).drop_duplicates("submitter_id"),
        pd.DataFrame(drug_rows),
    )


def list_open_maf_files(sess: requests.Session, timeout: int, case_ids: set[str], scope: str) -> list[dict]:
    fields = "file_id,file_name,file_size,cases.case_id,cases.submitter_id,cases.project.project_id"
    hits = paginate(
        "files",
        {"filters": maf_file_filters(scope), "fields": fields, "size": 100},
        timeout,
        sess,
    )
    keep = []
    for h in hits:
        cases = h.get("cases") or []
        if not cases:
            continue
        cid = cases[0].get("case_id")
        if case_ids and cid not in case_ids:
            continue
        keep.append(
            {
                "file_id": h.get("file_id") or h.get("id"),
                "file_name": h.get("file_name"),
                "file_size": h.get("file_size"),
                "case_id": cid,
                "submitter_id": cases[0].get("submitter_id"),
                "project_id": (cases[0].get("project") or {}).get("project_id"),
            }
        )
    # one MAF per case (prefer largest if duplicates)
    keep.sort(key=lambda x: int(x.get("file_size") or 0), reverse=True)
    by_case: dict[str, dict] = {}
    for row in keep:
        by_case.setdefault(row["case_id"], row)
    return list(by_case.values())


def download_file(sess: requests.Session, file_id: str, dest: pathlib.Path, timeout: int, force: bool) -> pathlib.Path:
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = f"{GDC}/data/{file_id}"
    # data endpoint wants no JSON content-type
    r = sess.get(url, headers={"User-Agent": USER_AGENT}, timeout=timeout, stream=True)
    r.raise_for_status()
    tmp = dest.with_suffix(dest.suffix + ".part")
    with open(tmp, "wb") as f:
        for chunk in r.iter_content(chunk_size=1 << 20):
            if chunk:
                f.write(chunk)
    tmp.replace(dest)
    return dest


def parse_maf_bytes(raw: bytes, submitter_id: str, project_id: str) -> list[dict]:
    if raw[:2] == b"\x1f\x8b":
        text = gzip.decompress(raw).decode("utf-8", errors="replace")
    else:
        text = raw.decode("utf-8", errors="replace")
    # skip comment lines
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    if not lines:
        return []
    header = lines[0].split("\t")
    idx = {name: i for i, name in enumerate(header)}
    need = ["Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"]
    if not all(c in idx for c in need):
        return []
    rows = []
    for ln in lines[1:]:
        parts = ln.split("\t")
        if len(parts) <= max(idx.values()):
            continue
        gene = parts[idx["Hugo_Symbol"]]
        klass = parts[idx["Variant_Classification"]]
        barcode = parts[idx["Tumor_Sample_Barcode"]]
        if not gene or gene == "Unknown":
            continue
        rows.append(
            {
                "submitter_id": submitter_id,
                "project_id": project_id,
                "Tumor_Sample_Barcode": barcode,
                "Hugo_Symbol": gene,
                "Variant_Classification": klass,
                "nonsilent": klass in NONSILENT,
            }
        )
    return rows


def fetch_mafs(
    sess: requests.Session,
    maf_files: list[dict],
    raw_dir: pathlib.Path,
    timeout: int,
    workers: int,
    force: bool,
) -> pd.DataFrame:
    raw_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []

    def one(meta: dict) -> list[dict]:
        dest = raw_dir / meta["file_name"]
        # fresh session per thread for safety
        s = session()
        path = download_file(s, meta["file_id"], dest, timeout=timeout, force=force)
        return parse_maf_bytes(path.read_bytes(), meta["submitter_id"], meta["project_id"])

    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(one, m) for m in maf_files]
        for i, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            rows.extend(fut.result())
            if i % 50 == 0 or i == len(futs):
                print(f"  parsed MAFs {i}/{len(futs)}", flush=True)
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    out = args.out
    raw = out / "raw"
    out.mkdir(parents=True, exist_ok=True)
    raw.mkdir(parents=True, exist_ok=True)
    sess = session()
    t0 = time.time()

    print(f"Fetching cases / survival / drugs (scope={args.scope}) …", flush=True)
    cases, survival, drugs = fetch_cases(sess, args.timeout, case_filters(args.scope))
    cases.to_csv(out / "cases.csv", index=False)
    survival.to_csv(out / "clinical_survival.csv", index=False)
    drugs.to_csv(out / "clinical_drugs.csv", index=False)
    print(f"  cases={len(cases)} survival={len(survival)} drug_rows={len(drugs)}", flush=True)
    if "project_id" in cases.columns:
        print("  projects:", cases["project_id"].value_counts().to_dict(), flush=True)

    print("Fetching full primary-site clinical (explore_2 drug KM) …", flush=True)
    _, survival_full, drugs_full = fetch_cases(sess, args.timeout, primary_site_filters())
    survival_full.to_csv(out / "clinical_survival_full_site.csv", index=False)
    drugs_full.to_csv(out / "clinical_drugs_full_site.csv", index=False)
    print(
        f"  full_site cases={len(survival_full)} drug_rows={len(drugs_full)} "
        f"with_agent={drugs_full['submitter_id'].nunique() if len(drugs_full) else 0}",
        flush=True,
    )

    maf_meta: list[dict] = []
    mut = pd.DataFrame()
    if not args.skip_maf:
        print("Listing open ensemble MAFs …", flush=True)
        maf_meta = list_open_maf_files(
            sess, args.timeout, set(cases["case_id"].astype(str)), args.scope
        )
        if args.max_maf_files and args.max_maf_files > 0:
            maf_meta = maf_meta[: args.max_maf_files]
        print(f"  maf files to download: {len(maf_meta)}", flush=True)
        pd.DataFrame(maf_meta).to_csv(raw / "maf_file_index.csv", index=False)
        print("Downloading + parsing MAFs …", flush=True)
        mut = fetch_mafs(sess, maf_meta, raw / "maf", args.timeout, args.workers, args.force)
        mut.to_csv(out / "mutations_maf_tidy.csv", index=False)
        print(
            f"  mutation rows={len(mut)} cases_with_maf={mut['submitter_id'].nunique() if len(mut) else 0}",
            flush=True,
        )
    else:
        print("Skipping MAF download (--skip-maf)", flush=True)
        mut_existing = out / "mutations_maf_tidy.csv"
        maf_index = raw / "maf_file_index.csv"
        if mut_existing.exists():
            mut = pd.read_csv(mut_existing, usecols=["submitter_id"])
        if maf_index.exists():
            maf_meta = [{"_": 1}] * int(len(pd.read_csv(maf_index)))

    projects = sorted(cases["project_id"].dropna().astype(str).unique().tolist()) if len(cases) else []
    n_mut_rows = 0
    if (out / "mutations_maf_tidy.csv").exists() and args.skip_maf:
        # Count rows without loading full MAF into memory twice.
        n_mut_rows = sum(1 for _ in open(out / "mutations_maf_tidy.csv", "rb")) - 1
    else:
        n_mut_rows = int(len(mut))
    manifest = {
        "downloaded_at": dt.datetime.utcnow().isoformat() + "Z",
        "primary_site": PRIMARY_SITE,
        "scope": args.scope,
        "projects": projects,
        "n_cases": int(len(cases)),
        "n_survival_with_time": int(survival["os_time_days"].notna().sum()),
        "n_drug_rows": int(len(drugs)),
        "n_cases_with_drug_agent": int(drugs["submitter_id"].nunique()) if len(drugs) else 0,
        "n_full_site_cases": int(len(survival_full)),
        "n_full_site_drug_rows": int(len(drugs_full)),
        "n_maf_files": int(len(maf_meta)),
        "n_mutation_rows": int(n_mut_rows),
        "gdc_api": GDC,
        "elapsed_sec": round(time.time() - t0, 1),
        "notes": [
            "Open-access GDC only (open Masked Somatic Mutation / ensemble MAF).",
            "Default scope open_mutation ≈ GDC Cohort Level MAF (~1471), near Mutation Frequency (~1614).",
            "clinical_*_full_site.csv = all primary-site cases (~5475) for explore_2 therapeutic-agent KM.",
            "Therapeutic agents from diagnoses.treatments (incomplete; non-randomized).",
        ],
    }
    (out / "DOWNLOAD_MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("Wrote", out)
    print(json.dumps(manifest, indent=2))

if __name__ == "__main__":
    main()
