#!/usr/bin/env python3
"""Write FIGURE_QA_REPORT.md comparing computed vs canonical headline metrics."""

from __future__ import annotations

import pathlib
from datetime import datetime, timezone

from figures.data_loaders import compute_snapshot_metrics
from figures.metrics_contract import CANONICAL, DEFAULT_TOL

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "madrix" / "results" / "figures" / "FIGURE_QA_REPORT.md"


def write_report(path: pathlib.Path = OUT) -> pathlib.Path:
    snap = compute_snapshot_metrics()
    lines = [
        "# Figure QA report",
        "",
        f"Generated: {datetime.now(timezone.utc).isoformat()}",
        "",
        "| Metric | Canonical | Computed | Δ | Status |",
        "|--------|----------:|---------:|--:|--------|",
    ]
    mismatches = 0
    for key, expected in CANONICAL.items():
        if key not in snap:
            continue
        actual = snap[key]
        if isinstance(expected, int):
            delta = int(actual) - int(expected)
            ok = delta == 0
        else:
            delta = float(actual) - float(expected)
            ok = abs(delta) <= DEFAULT_TOL
        if not ok:
            mismatches += 1
        status = "OK" if ok else "DRIFT"
        if isinstance(expected, int):
            lines.append(f"| `{key}` | {expected} | {int(actual)} | {delta} | {status} |")
        else:
            lines.append(f"| `{key}` | {expected:.6f} | {float(actual):.6f} | {delta:+.6f} | {status} |")
    lines.extend(["", f"**Mismatches:** {mismatches}", ""])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


if __name__ == "__main__":
    p = write_report()
    print(f"wrote {p}")
