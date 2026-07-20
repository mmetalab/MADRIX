#!/usr/bin/env python3
"""Thin wrapper — canonical script: exploration/plot_E1_mutation_status.py."""

from __future__ import annotations

import runpy
import sys
from pathlib import Path

_SCRIPT = Path(__file__).resolve().parents[1] / "exploration" / "plot_E1_mutation_status.py"
sys.path.insert(0, str(_SCRIPT.parent))
runpy.run_path(str(_SCRIPT), run_name="__main__")
