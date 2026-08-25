# Public repository audit

The 2026-08-25 release cleanup reduced MADRIX to the mutation-aware model and the exact Figure 1-5 reproduction surface.

## Retained

- Vendored CPA package and its focused tests.
- The `madrix.scripts` package: MutationEmbedding, Tahoe few-shot/per-line/transfer workflows, Maynard tissue workflows, and essential local-data provisioning.
- Figure 1 editable source, Figure 2 raw-data lineage, Figure 3 model workflows, and the committed processed-input boundary for Figures 4-5.
- Canonical reference figures, four executed notebooks, compact offline inputs, and 25 PDF/PNG panel pairs.
- Required local Tahoe, sci-Plex, Maynard, drug-table, and compact TCGA inputs. These remain ignored by Git.

## Removed

- Adagrasib/CCR/CRISPR, external KRAS, and external PDX experiment families.
- Superseded main/supplementary panel systems, post-hoc sensitivity branches, manuscript builders, project plans, and legacy notebooks.
- Training logs, checkpoints, model/embedding caches, retired results, and transient metadata.
- Root-level CPA autosave artifacts, the legacy `setup.py`, numbered duplicate files, and redundant exploration dependency/style files.
- Redundant raw downloads and intermediate matrices once a required processed local input was retained.
- Optional cisplatin/DNA-repair, Maynard DEG/embedding, and broad TCGA/GDC plotting branches superseded by the canonical notebooks.
- Four superseded TCGA/PTN exports; the three-gene primary-site GDC provenance set is retained locally.

The public release treats `madrix/results/*/figure_inputs/` as the supported figure-reproduction boundary. Upstream raw-data and model workflows require local data and may generate ignored caches/checkpoints.

MADRIX-owned noncanonical metrics and reports now default to `output/`, caches to
`madrix/cache/`, and explicit models to `lightning_logs/`. CPA's upstream
implicit-save behavior remains unchanged for external callers.
