# Tahoe 27-line availability audit

Audit date: 2026-07-01.

## Question

Can we build the full **27 lung-line** Tahoe subset now, or are we still limited to the 15-line materialization?

## Short answer

**Not from the current local cache.** The local h5ad and the 122 cached expression shards contain the same **15/27** lung lines. The remaining 12 lines are present in Tahoe `cell_line_metadata`, but I could not conclusively verify expression/obs rows for them through the remote APIs during this audit because broad remote parquet reads timed out and the Hugging Face datasets-server index for `obs_metadata` was intermittently loading/corrupted.

Practical decision: **do not start a 27-line materialization yet.** First run a resumable targeted remote audit that maps the 12 missing Cellosaur IDs to expression shards. If it finds rows, build a targeted downloader; if it returns zero rows, the current Tahoe release is effectively 15 lung expression lines for our purposes despite listing 27 lung lines in metadata.

## Local facts

Tahoe `cell_line_metadata` lists **27** lung lines:

| Present locally? | Cell lines |
|---|---|
| yes, in `tahoe_lung_full.h5ad` and cached shards | A-427, A549, HOP62, NCI-H1573, NCI-H1792, NCI-H2030, NCI-H2122, NCI-H23, NCI-H2347, NCI-H460, NCI-H596, NCI-H661, SHP-77, SW 1271, SW 900 |
| missing locally | Calu-1, EKVX, HOP-92, LU65, LU99, NCI-H1155, NCI-H1299, NCI-H1373, NCI-H1385, NCI-H2087, NCI-H358, SW 1573 |

Current h5ad coverage:

- `datasets/tahoe_lung_full.h5ad`: 40,707 cells x 5,000 HVG.
- 15 lung lines.
- 13/15 lines hit the 3,000-cell cap; NCI-H2122 has 1,028 cells; NCI-H596 has 679 cells.

Cached expression shard coverage:

- `datasets/tahoe_shards/`: 122 cached `train-*.parquet` shards, 11 GB.
- The same 15 lines are present.
- All 12 missing lines have **0 cached cells**.

## Remote facts checked

Remote dataset builder metadata reports:

- `expression_data`: 95,624,334 rows, 3,388 expression parquet shards.
- `obs_metadata`: 100,648,790 rows, one `metadata/obs_metadata.parquet`.
- `cell_line_metadata`: 1,000 rows, including 27 lung lines.

Hugging Face repo file listing confirms:

- `data/train-00000-of-03388.parquet` through `data/train-03387-of-03388.parquet`.
- `metadata/obs_metadata.parquet`.
- `metadata/cell_line_metadata.parquet`, `drug_metadata.parquet`, `gene_metadata.parquet`, and `sample_metadata.parquet`.

Remote API sanity checks:

- `obs_metadata` filter for known-present lines worked at least once:
  - A549 returned 2,664,482 rows.
  - HOP62 returned 3,420,378 rows.
- Filters for missing lines were mixed:
  - Some missing-line filters returned 0 rows.
  - Others returned Hugging Face index errors such as “dataset index is loading” or “DuckDB database file is invalid or corrupted.”
- Direct remote parquet scans through `HfFileSystem` were not reliable in this environment: expression-shard and `obs_metadata` reads stalled/timed out.

## Interpretation

There are two distinct meanings of “available”:

1. **Metadata available:** yes. Tahoe metadata names 27 lung cell lines and gives Cellosaur/DepMap IDs for them.
2. **Expression rows available and practically materializable:** not yet proven. Local cache has only 15. Remote index checks do not currently provide a clean positive result for the 12 missing lines.

So the 27-line materialization is **not cleared** yet. It needs a targeted remote audit, not another broad `snapshot_download`.

## Recommended next audit

Build a resumable script that:

1. Loads the 12 missing `Cell_ID_Cellosaur` IDs from `cell_line_metadata`.
2. Queries `obs_metadata` by both `cell_name` and `cell_line` using the datasets-server filter API when the index is healthy.
3. If the API remains unstable, scans remote expression shards one at a time with strict per-file timeouts, reading only `cell_line_id`, and writes progress after each shard.
4. Outputs:
   - `cell_name`
   - `Cell_ID_Cellosaur`
   - remote obs row count
   - remote expression row count
   - candidate shard filenames
   - feasibility status: `materializable`, `metadata_only`, or `unknown_api_unstable`

Only after at least one missing line is confirmed in expression shards should we implement `run_tahoe_27line_materialize.py`.

## Decision for the project frame

For now, keep the current Tahoe result framed as a **15-line limitation**:

- zero-shot held-out-line genotype conditioning fails at 15 lines;
- few-shot mutation-aware transfer helps relatively;
- the line-diversity unlock remains plausible but unproven until the targeted remote audit confirms expression rows for the 12 missing lines.
