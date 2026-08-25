#!/usr/bin/env python3
"""Discover and download Maynard et al. 2020 lung tissue data from 3CA."""

from __future__ import annotations

import argparse
import datetime as dt
import email.message
import json
import pathlib
import re
import tarfile
from urllib.parse import unquote, urljoin, urlparse

import requests
from bs4 import BeautifulSoup

from madrix.scripts.common.paths import REPO_ROOT

ROOT = REPO_ROOT
DEFAULT_OUT = ROOT / "datasets" / "tissue_maynard" / "raw"
LUNG_URL = "https://www.weizmann.ac.il/sites/3CA/lung"
USER_AGENT = "Mozilla/5.0 (cpa-maynard-downloader)"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Download Maynard 2020 data from 3CA.")
    p.add_argument("--out", type=pathlib.Path, default=DEFAULT_OUT)
    p.add_argument("--source-url", default=LUNG_URL)
    p.add_argument("--dry-run", action="store_true", help="discover/probe only; do not write data")
    p.add_argument("--force", action="store_true", help="redownload files that already exist")
    p.add_argument("--extract", action="store_true", help="extract downloaded .tar.gz archives")
    p.add_argument(
        "--asset-keys",
        default="all",
        help="comma-separated asset keys to download, or 'all'",
    )
    p.add_argument("--timeout", type=int, default=60)
    return p.parse_args()


def session() -> requests.Session:
    s = requests.Session()
    s.headers.update({"User-Agent": USER_AGENT})
    return s


def clean_text(text: str) -> str:
    return " ".join(text.split())


def asset_key_from_cell(td, label: str, href: str) -> str:
    classes = set(td.get("class") or [])
    for cls in classes:
        if cls.startswith("views-field-field-"):
            key = cls.replace("views-field-field-", "").replace("-", "_")
            if key == "meta_data":
                return "metadata"
            return key
    label_l = label.lower()
    if "data" in label_l and "meta" not in label_l:
        return "data"
    if "meta" in label_l:
        return "metadata"
    path = urlparse(href).path.rstrip("/").split("/")[-2:]
    return "_".join(path) if path else re.sub(r"[^a-z0-9]+", "_", label_l).strip("_")


def discover_assets(source_url: str, timeout: int) -> dict:
    s = session()
    r = s.get(source_url, timeout=timeout)
    r.raise_for_status()
    soup = BeautifulSoup(r.text, "html.parser")
    row = None
    for tr in soup.find_all("tr"):
        if "maynard et al. 2020" in clean_text(tr.get_text(" ", strip=True)).lower():
            row = tr
            break
    if row is None:
        raise RuntimeError("Could not find Maynard et al. 2020 row on the 3CA lung page")

    study = {"title": "Maynard et al. 2020"}
    for td in row.find_all("td"):
        classes = set(td.get("class") or [])
        value = clean_text(td.get_text(" ", strip=True))
        if "views-field-field-disease" in classes:
            study["disease"] = value
        elif "views-field-field-technology" in classes:
            study["technology"] = value
        elif "views-field-field-samples" in classes:
            study["samples"] = value
        elif "views-field-field-cells" in classes:
            study["cells"] = value

    assets = []
    for td in row.find_all("td"):
        for a in td.find_all("a"):
            href = a.get("href")
            if not href:
                continue
            label = clean_text(a.get_text(" ", strip=True)) or clean_text(a.get("aria-label") or "")
            abs_url = urljoin(source_url, href)
            key = asset_key_from_cell(td, label, abs_url)
            kind = "archive" if any(x in abs_url.lower() for x in [".tar.gz", ".tgz", "dropbox.com"]) else "html"
            assets.append({"key": key, "label": label, "url": abs_url, "kind": kind})

    # Keep one asset per key, preserving the first row order.
    unique = {}
    for asset in assets:
        unique.setdefault(asset["key"], asset)
    return {"study": study, "assets": list(unique.values())}


def content_disposition_filename(header: str | None) -> str | None:
    if not header:
        return None
    msg = email.message.Message()
    msg["content-disposition"] = header
    params = msg.get_params(header="content-disposition") or []
    for key, value in params:
        if key.lower() == "filename*" and "''" in value:
            return unquote(value.split("''", 1)[1])
    filename = msg.get_filename()
    return unquote(filename) if filename else None


def filename_for(asset: dict, response: requests.Response | None = None) -> str:
    if response is not None:
        name = content_disposition_filename(response.headers.get("content-disposition"))
        if name:
            return name
    parsed = urlparse(asset["url"])
    name = pathlib.Path(parsed.path).name
    if name and "." in name:
        return name
    suffix = ".tar.gz" if asset["kind"] == "archive" else ".html"
    return f"{asset['key']}{suffix}"


def probe(asset: dict, timeout: int) -> dict:
    s = session()
    try:
        r = s.head(asset["url"], timeout=timeout, allow_redirects=True)
        r.raise_for_status()
        return {
            "status_code": r.status_code,
            "final_url": r.url,
            "content_type": r.headers.get("content-type"),
            "content_length": int(r.headers["content-length"])
            if r.headers.get("content-length", "").isdigit()
            else None,
            "filename": filename_for(asset, r),
            "method": "HEAD",
        }
    except Exception as exc:
        return {
            "warning": f"probe_failed: {repr(exc)}",
            "filename": filename_for(asset),
            "method": "HEAD",
        }


def download(asset: dict, outdir: pathlib.Path, timeout: int, force: bool) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    s = session()
    provisional = outdir / filename_for(asset)
    tmp = provisional.with_suffix(provisional.suffix + ".part")
    headers = {}
    resume_from = 0 if force or not tmp.exists() else tmp.stat().st_size
    if resume_from:
        headers["Range"] = f"bytes={resume_from}-"

    with s.get(asset["url"], stream=True, timeout=timeout, allow_redirects=True, headers=headers) as r:
        r.raise_for_status()
        filename = filename_for(asset, r)
        path = outdir / filename
        tmp = path.with_suffix(path.suffix + ".part")
        if path.exists() and not force:
            return {
                "status": "skipped_exists",
                "path": str(path),
                "bytes": path.stat().st_size,
                "filename": filename,
                "final_url": r.url,
            }

        mode = "ab" if resume_from and r.status_code == 206 else "wb"
        if mode == "wb":
            resume_from = 0
        total = resume_from
        print(f"[download] {asset['key']} -> {path.name} starting at {resume_from:,} bytes", flush=True)
        with tmp.open(mode) as fh:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if not chunk:
                    continue
                fh.write(chunk)
                total += len(chunk)
                if total and total % (25 * 1024 * 1024) < len(chunk):
                    print(f"[download] {asset['key']} {total / (1024 * 1024):.1f} MB", flush=True)
        tmp.replace(path)
        return {
            "status": "downloaded",
            "path": str(path),
            "bytes": total,
            "filename": filename,
            "final_url": r.url,
            "content_type": r.headers.get("content-type"),
        }


def safe_extract_tar(path: pathlib.Path, outdir: pathlib.Path) -> list[str]:
    extracted = []
    target_root = outdir.resolve()
    with tarfile.open(path, "r:*") as tf:
        for member in tf.getmembers():
            dest = (outdir / member.name).resolve()
            if not str(dest).startswith(str(target_root)):
                raise RuntimeError(f"Unsafe tar member path: {member.name}")
        tf.extractall(outdir)
        extracted = [m.name for m in tf.getmembers()]
    return extracted


def selected_assets(assets: list[dict], asset_keys: str) -> list[dict]:
    if asset_keys == "all":
        return assets
    wanted = {x.strip() for x in asset_keys.split(",") if x.strip()}
    missing = wanted - {a["key"] for a in assets}
    if missing:
        raise ValueError(f"Requested asset keys not found: {sorted(missing)}")
    return [a for a in assets if a["key"] in wanted]


def main() -> None:
    args = parse_args()
    found = discover_assets(args.source_url, args.timeout)
    assets = selected_assets(found["assets"], args.asset_keys)
    manifest = {
        "source_url": args.source_url,
        "discovered_at": dt.datetime.now(dt.timezone.utc).isoformat(),
        "study": found["study"],
        "dry_run": bool(args.dry_run),
        "assets": [],
    }

    for asset in assets:
        print(f"[asset] {asset['key']} {asset['url']}", flush=True)
        entry = dict(asset)
        entry["probe"] = probe(asset, args.timeout)
        if args.dry_run:
            entry["status"] = "dry_run"
        else:
            result = download(asset, args.out, args.timeout, args.force)
            entry.update(result)
            path = pathlib.Path(result["path"])
            if args.extract and path.suffixes[-2:] == [".tar", ".gz"]:
                extract_dir = args.out / path.name.replace(".tar.gz", "")
                extract_dir.mkdir(parents=True, exist_ok=True)
                entry["extracted_to"] = str(extract_dir)
                entry["extracted_members"] = safe_extract_tar(path, extract_dir)
        manifest["assets"].append(entry)

    if not args.dry_run:
        args.out.mkdir(parents=True, exist_ok=True)
        manifest_path = args.out / "maynard_3ca_manifest.json"
        manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        print(f"wrote {manifest_path}")

    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
