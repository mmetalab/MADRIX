#!/usr/bin/env python3
"""Emit per-panel caption markdown files."""

from __future__ import annotations

import pathlib

from figures.panels_v2.export_panel import panel_outdir
from figures.panels_v2.panel_registry import PANELS, PANELS_BY_STEM

ROOT = pathlib.Path(__file__).resolve().parents[2]


def _caption_body(spec) -> str:
    keys = "\n".join(f"- {k}" for k in spec.key_numbers) if spec.key_numbers else "- (see figure)"
    return f"""# {spec.stem} — Panel {spec.letter.upper()}: {spec.title}

**File:** `{spec.filename}.pdf`
**Act:** {spec.act}

## What this panel shows
{spec.what}

## Why this visualization
{spec.why}

## Key numbers
{keys}

## Biological meaning
{spec.meaning}

## Provenance
`madrix/{spec.provenance}`
"""


def write_captions(stems: list[str] | None = None) -> list[pathlib.Path]:
    stems = stems or list(PANELS_BY_STEM.keys())
    written: list[pathlib.Path] = []
    for stem in stems:
        outdir = panel_outdir(stem)
        cap_dir = outdir / "captions"
        cap_dir.mkdir(parents=True, exist_ok=True)
        index_lines = [f"# {stem} — panel index", ""]
        for spec in PANELS_BY_STEM.get(stem, []):
            path = cap_dir / f"{spec.filename}.md"
            path.write_text(_caption_body(spec), encoding="utf-8")
            written.append(path)
            index_lines.append(f"- **{spec.letter}** `{spec.filename}` — {spec.title}")
        (outdir / "PANEL_INDEX.md").write_text("\n".join(index_lines) + "\n", encoding="utf-8")
        written.append(outdir / "PANEL_INDEX.md")
    return written


if __name__ == "__main__":
    paths = write_captions()
    print(f"wrote {len(paths)} caption/index files")
