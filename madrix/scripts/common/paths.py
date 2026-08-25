"""Repository paths shared by MADRIX command modules."""

from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[3]
DATASETS = REPO_ROOT / "datasets"
RESULTS = REPO_ROOT / "madrix" / "results"
CACHE = REPO_ROOT / "madrix" / "cache"
LIGHTNING_LOGS = REPO_ROOT / "lightning_logs"
OUTPUT = REPO_ROOT / "output"
MODELING_OUTPUT = OUTPUT / "modeling"
DATA_QC_OUTPUT = OUTPUT / "data_qc"
