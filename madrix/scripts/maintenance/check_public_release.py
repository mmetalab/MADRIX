#!/usr/bin/env python3
"""Fail if generated, stale, broken, or oversized files could enter a release."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pathspec

from madrix.scripts.common.paths import REPO_ROOT

ROOT = REPO_ROOT
MAX_PUBLIC_BYTES = 10 * 1024 * 1024
EXPECTED_RESULT_ENTRIES = {
    "README.md", "FIGURE_MANIFEST.json", "Figures_MADRIX", "01_data_exploration",
    "02_modeling_performance", "03_clinical_comutation", "04_scrna_biology",
}
FORBIDDEN_ROOT_FILES = {
    "CPA_info.json", "history.csv", "model.pt", ".gitignore 2", "setup.py",
}
TRANSIENT_PARTS = {"__pycache__", ".pytest_cache", ".ipynb_checkpoints"}
GENERATED_TREES = ("madrix/cache", "lightning_logs", "output", "build", "dist")
STALE_RESULT_TOKENS = (
    "madrix/results/02_modeling_performance/molformer_tahoe15_cache.npz",
    "madrix/results/04_scrna_biology/tissue_maynard_v2",
    "madrix/results/04_scrna_biology/tissue_maynard_lopo",
    "madrix/results/04_scrna_biology/egfr_osi_shp77_bridge",
    "madrix/results/figures/cell",
)
TEXT_SUFFIXES = {".py", ".md", ".toml", ".json", ".txt", ".yaml", ".yml"}
MARKDOWN_LINK = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
NUMBERED_DUPLICATE = re.compile(r" \d+(?:\.[^.]+)?$")
NUMBERED_DUPLICATE_EXCEPTIONS = {"madrix/results/Figures_MADRIX/Figure 1.png"}


def _nonempty(path: Path) -> bool:
    return path.exists() and (path.is_file() or any(path.rglob("*")))


def _broken_markdown_links(files: list[Path]) -> list[str]:
    broken: list[str] = []
    for document in files:
        text = document.read_text(encoding="utf-8", errors="replace")
        for raw in MARKDOWN_LINK.findall(text):
            target = raw.strip().strip("<>").split(maxsplit=1)[0]
            if not target or target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            path_text = target.split("#", 1)[0]
            if not path_text:
                continue
            candidate = (document.parent / path_text).resolve()
            if not candidate.exists():
                rel = document.relative_to(ROOT).as_posix()
                broken.append(f"{rel} -> {target}")
    return broken


def main(argv: list[str] | None = None) -> int:
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    ignore = pathspec.PathSpec.from_lines("gitwildmatch", (ROOT / ".gitignore").read_text().splitlines())

    forbidden = sorted(name for name in FORBIDDEN_ROOT_FILES if (ROOT / name).exists())
    numbered = []
    transient = []
    public: list[Path] = []
    leaks: list[tuple[int, str]] = []
    stale: list[str] = []
    markdown: list[Path] = []

    for path in ROOT.rglob("*"):
        if not path.is_file() or ".git" in path.parts:
            continue
        rel = path.relative_to(ROOT).as_posix()
        if path.name == ".DS_Store" or any(part in TRANSIENT_PARTS for part in path.parts):
            transient.append(rel)
        if NUMBERED_DUPLICATE.search(path.name) and rel not in NUMBERED_DUPLICATE_EXCEPTIONS:
            numbered.append(rel)
        ignored = ignore.match_file(rel)
        if ignored:
            continue
        public.append(path)
        if path.stat().st_size > MAX_PUBLIC_BYTES:
            leaks.append((path.stat().st_size, rel))
        if rel.startswith("datasets/") and rel != "datasets/README.md":
            leaks.append((path.stat().st_size, rel))
        if path.suffix.lower() == ".md":
            markdown.append(path)
        if path.suffix.lower() in TEXT_SUFFIXES and rel != "madrix/scripts/maintenance/check_public_release.py":
            text = path.read_text(encoding="utf-8", errors="replace")
            for token in STALE_RESULT_TOKENS:
                if token in text:
                    stale.append(f"{rel}: {token}")

    generated = [entry for entry in GENERATED_TREES if _nonempty(ROOT / entry)]
    results = ROOT / "madrix" / "results"
    assert {path.name for path in results.iterdir()} == EXPECTED_RESULT_ENTRIES
    loose_python = [path.name for path in (ROOT / "madrix").glob("*.py") if path.name != "__init__.py"]
    assert not loose_python, f"loose Python files remain under madrix/: {loose_python}"

    manifest = json.loads((results / "FIGURE_MANIFEST.json").read_text())
    for figure in manifest["figures"].values():
        assert (results / figure["reference"]).is_file()
        assert (results / figure["notebook"]).is_file()
        for panel in figure["panels"].values():
            for rel in panel["inputs"] + panel["outputs"]:
                assert (results / rel).is_file(), rel
            for rel in panel["upstream"]:
                assert (ROOT / rel).is_file(), rel

    assert (ROOT / "docs" / "upstream_cpa.md").is_file()
    broken_links = _broken_markdown_links(markdown)
    assert not forbidden, f"forbidden root files remain: {forbidden}"
    assert not numbered, f"numbered duplicate files remain: {numbered[:20]}"
    assert not transient, f"transient files remain: {transient[:20]}"
    assert not generated, f"generated trees contain files: {generated}"
    assert not stale, f"stale result paths remain: {stale[:20]}"
    assert not broken_links, f"broken local documentation links: {broken_links[:20]}"
    assert not leaks, f"Git-visible large/local files: {sorted(leaks, reverse=True)[:20]}"

    print(json.dumps({
        "status": "ok",
        "git_visible_files": len(public),
        "git_visible_bytes": sum(path.stat().st_size for path in public),
        "largest_git_visible_file": max(
            ((path.stat().st_size, path.relative_to(ROOT).as_posix()) for path in public), default=(0, None)
        ),
        "documentation_files_checked": len(markdown),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
