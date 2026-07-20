# Lung Cancer Perturbation Datasets — Research Reference

> **Status note (2026-07-07).** This page is retained as the broad candidate-dataset research reference. The current IMPACT manuscript uses sci-Plex 3 A549, Tahoe-100M lung full, and Maynard V2/LOPO; sci-Plex 2, combo-sciplex, LINCS, DepMap full-panel genotypes, and Tahoe-27 expansion are deferred or out-of-scope for the active result package.

A comparison of five candidate datasets for the **mutation-aware lung cancer chemCPA** project ([lung_cancer_mutation_aware.md](lung_cancer_mutation_aware.md)), evaluated on three questions:

1. Which contain **lung cancer cell lines** (and how many)?
2. Do they carry **mutation information** (bundled vs. external join)?
3. How many **drugs are suitable for training** (canonical SMILES + dose + single-agent + enough samples)?

Findings were produced by a parallel deep-research sweep, each report **adversarially verified** against primary sources (HuggingFace dataset-server APIs, GEO, Zenodo, Cellosaurus, the original papers). Numeric claims cite primary sources; corrections from the verification pass are folded in.

---

## Comparison table

| Dataset | Lung cancer lines | Mutation info | Training-suitable drugs | Format / size | CPA fit |
|---|---|---|---|---|---|
| **Tahoe-100M** | **27** (25 NSCLC + 2 SCLC) | **Bundled, driver-only** (`cell_line_metadata`); DepMap + Cellosaurus keyed | **379** single-agent, all w/ SMILES + dose | Parquet (HF) / per-plate h5ad; **~1.75 TB** total, ~23 GB/plate; CC0 | **High** |
| **sci-Plex 3** | **1** (A549) | External DepMap join | **188** single-agent, 4 doses; SMILES via lookup | h5ad ~2.5 GB (Zenodo); CC-BY-4.0 | **High** (chemistry) |
| **sci-Plex 2** | **1** (A549) | External DepMap join | **4** single-agent, 7-point dose | h5ad 145 MB (Zenodo); CC-BY-4.0 | **High** (dose unit test) |
| **combo-sciplex** | **1** (A549) | External DepMap join | **6** singles (+25 pairwise combos); 1 µM only | h5ad ~0.5–1 GB (GDrive); 63,378 × 5,000 HVG | **High** (combo benchmark) |
| **LINCS L1000 / CMap 2020** | **~8 NSCLC** (3 high-conf) | External DepMap join | **~12,487** (bulk trt_cp lvl-5) | GCTX (HDF5) + TSV; lvl-5 ~30 GB; academic-only | **Medium** (bulk) |

---

## Direct answers

**1. Lung cancer cell lines.** All five datasets contain lung cancer cells, but only **Tahoe-100M (27)** and **LINCS (~8)** have *multiple* lung lines — the prerequisite for mutation-conditioned cross-line generalization. sci-Plex 2/3 and combo-sciplex are **A549-only**: a single lung genotype, so the mutation covariate is constant and they cannot test cross-line generalization.

**2. Mutation information.** Only **Tahoe-100M bundles it** (curated driver-only annotations in `cell_line_metadata`). Every other dataset needs an **external DepMap/CCLE join**, keyed by cell-line name → Cellosaurus CVCL → DepMap ACH-ID. No dataset ships a full somatic panel; full SNV/CNV always requires DepMap (recommend pinning **25Q2**).

**3. Training-suitable drug counts.** Tahoe **379** · sci-Plex 3 **188** · LINCS **~12,487** (bulk) · sci-Plex 2 **4** · combo-sciplex **6 singles** (+25 combos). Criteria: canonical SMILES resolvable, dose present, single-agent (combos counted separately), ≥3 cells/condition (single-cell) or ≥1 replicate (bulk).

---

## What "mutation info" means here — and what a "DepMap join" is

The "Mutation info" column answers a narrow question: **does the dataset itself tell you which genes are mutated in each cell line, or do you have to fetch that separately?**

- **DepMap** = the [Cancer Dependency Map](https://depmap.org/portal/) (Broad Institute) — a public resource that has genomically characterized ~2,000 human cancer cell lines. Its quarterly releases (e.g. **25Q2**) ship tables such as `OmicsSomaticMutations.csv` (per-line SNVs/indels), `OmicsCNGene.csv` (copy-number), and expression. DepMap is the *de facto* standard source of cell-line genotypes.

- **"Bundled"** (only Tahoe-100M) means the mutation annotations travel **inside the dataset's own files** — Tahoe's `cell_line_metadata` config carries `Driver_Gene_Symbol`, `Driver_VarType`, etc. You can build the mutation feature with zero extra downloads. (Tahoe ships only a *curated driver list*, not the full somatic panel — for the complete SNV/CNV set you'd still go to DepMap.)

- **"External DepMap join"** (every other dataset) means the dataset gives you a **cell-line name but no mutations**. To get a genotype you fetch DepMap's tables separately and **merge** ("join", in the database sense — match rows from two tables on a shared key) the mutation rows onto your cells.

  The join is a chain of standardized identifiers:

  ```
  dataset cell-line name   →   Cellosaurus CVCL-ID   →   DepMap ACH-ID   →   DepMap mutation rows
       "A549"                    CVCL_0023                 ACH-000681            KRAS G12S, STK11 Q37*, …
  ```

  Practically this is a **one-time, deterministic lookup** — cell-line names are standardized, [Cellosaurus](https://www.cellosaurus.org/) publishes the name↔CVCL↔DepMap cross-references, so "external join" is low-effort, *not* a blocker. The two things that bite you: (1) you must **pin one DepMap release** so features are consistent across datasets, and (2) you must **fix any wrong Cellosaurus IDs** before joining (see the LINCS corrections below) or you'll attach the wrong genotype.

So the column really means: **Tahoe = mutations come free; everyone else = one DepMap lookup away.** Because sci-Plex 2/3 and combo-sciplex are A549-only, that lookup yields a single fixed genotype (a constant covariate); only Tahoe (27 lines) and LINCS (~8 lines) give enough genotype diversity to *train* mutation-conditioned models.

---

## Detailed cell-line inventory

> Driver mutations shown are the well-characterized hallmarks per Cellosaurus / DepMap / COSMIC. For Tahoe these are partly bundled; for all others they require the DepMap join described above. Verified-correct Cellosaurus IDs are used throughout.

### Tahoe-100M — 27 lung lines (25 NSCLC + 2 SCLC)

| Cell line | Cellosaurus | Subtype | Key driver mutations |
|---|---|---|---|
| A549 | CVCL_0023 | NSCLC adenocarcinoma | KRAS G12S, STK11, CDKN2A/B del, SMARCA4 |
| A-427 | CVCL_1055 | NSCLC adenocarcinoma | KRAS, TP53 |
| EKVX | CVCL_1195 | NSCLC adenocarcinoma | KRAS, CDKN2A |
| HOP-62 | CVCL_1285 | NSCLC adenocarcinoma | KRAS-mutant (per DepMap) |
| NCI-H23 | CVCL_1547 | NSCLC adenocarcinoma | KRAS G12C, TP53, STK11 |
| NCI-H358 | CVCL_1559 | NSCLC adenocarcinoma | KRAS G12C, TP53 del, ERBB3 |
| NCI-H1373 | CVCL_1465 | NSCLC adenocarcinoma | KRAS, TP53, CDKN2A, NF1, ATM |
| NCI-H1573 | CVCL_1478 | NSCLC adenocarcinoma | KRAS G12A, TP53 |
| NCI-H1792 | CVCL_1495 | NSCLC adenocarcinoma | KRAS G12C, TP53 |
| NCI-H2030 | CVCL_1517 | NSCLC adenocarcinoma | KRAS G12C, TP53, STK11 |
| NCI-H2087 | CVCL_1524 | NSCLC adenocarcinoma | NRAS, BRAF |
| NCI-H2122 | CVCL_1531 | NSCLC adenocarcinoma | KRAS G12C, TP53, STK11 |
| NCI-H2347 | CVCL_1550 | NSCLC adenocarcinoma | NRAS |
| SW 1573 | CVCL_1720 | NSCLC adenocarcinoma *(minimally invasive)* | KRAS |
| HOP-92 | CVCL_1286 | NSCLC large cell | NF1, TP53, GNAS, ACVR2A, SOS1 |
| NCI-H460 | CVCL_0459 | NSCLC large cell | KRAS Q61H, PIK3CA, CDKN2A |
| NCI-H661 | CVCL_1577 | NSCLC large cell | TP53, RB1 |
| NCI-H1155 | CVCL_1456 | NSCLC large cell | (large-cell; KRAS/NRAS pathway) |
| NCI-H1299 | CVCL_0060 | NSCLC large cell / non-adeno | NRAS Q61K, TP53 del |
| NCI-H1385 | CVCL_1466 | NSCLC large cell | KRAS |
| LU65 | CVCL_1392 | NSCLC large cell | KRAS, EGFR, CDKN2A, STK11, TP53, RB1 |
| LU99 | CVCL_3015 | NSCLC large/giant cell | KRAS, CDKN2A/B del, PIK3CA, NF2 |
| Calu-1 | CVCL_0608 | NSCLC squamous | KRAS G12C, TP53 del, TERT promoter |
| SW 900 | CVCL_1731 | NSCLC squamous | KRAS, TP53 |
| NCI-H596 | CVCL_1571 | NSCLC adenosquamous | MET exon-14 skipping, TP53 |
| **SHP-77** | CVCL_1693 | **SCLC** (classic variant) | (small-cell; RB1/TP53 expected) |
| **SW 1271** | CVCL_1716 | **SCLC** | (small-cell) |

KRAS is mutated in the large majority — this is a KRAS-driven NSCLC panel. Actionable-driver diversity is modest: EGFR appears only in LU65; no ALK/ROS1/RET fusion lines; SCLC limited to 2 lines.

### sci-Plex 3 — 3 lines total, **1 lung**

| Cell line | Cellosaurus | Lineage | Key drivers |
|---|---|---|---|
| **A549** | CVCL_0023 | **Lung — NSCLC adenocarcinoma** | KRAS G12S, STK11/LKB1 loss, CDKN2A loss, KEAP1 |
| MCF7 | CVCL_0031 | Breast (non-lung) | PIK3CA, GATA3, CDH1 |
| K562 | CVCL_0004 | Leukemia / CML (non-lung) | BCR-ABL1 fusion |

Only A549 is lung. Mutations not bundled → DepMap join.

### sci-Plex 2 — **1 lung line**

| Cell line | Cellosaurus | Subtype | Key drivers |
|---|---|---|---|
| **A549** | CVCL_0023 | NSCLC adenocarcinoma | KRAS G12S (hom), STK11 Q37* (hom), CDKN2A loss; TP53 wild-type |

A549-only. Mutations not bundled → DepMap join.

### combo-sciplex — **1 lung line**

| Cell line | Cellosaurus | Subtype | Key drivers |
|---|---|---|---|
| **A549** | CVCL_0023 | NSCLC adenocarcinoma | KRAS G12S (hom), CDKN2A/B del, KEAP1; TP53 wild-type |

A549-only (this is the CPA combinatorial benchmark). Mutations not bundled → DepMap join; with one line the genotype is a constant covariate.

### LINCS L1000 / CMap 2020 — ~8 NSCLC lines (Cellosaurus IDs corrected)

| Cell line | Cellosaurus (corrected) | Confidence | Subtype | Key drivers |
|---|---|---|---|---|
| A549 | CVCL_0023 | high | NSCLC adenocarcinoma | KRAS G12S, STK11 loss, CDKN2A loss, KEAP1 |
| HCC515 | CVCL_5136 | high | NSCLC adenocarcinoma | CDKN2A loss, TP53 |
| NCI-H1299 | CVCL_0060 | high | NSCLC large cell | NRAS Q61K, TP53 null, p14ARF loss |
| NCI-H2073 | **CVCL_1521** *(was CVCL_1535)* | medium | NSCLC adenocarcinoma | (DepMap join) |
| NCI-H1819 | **CVCL_1497** *(was CVCL_1496)* | medium | NSCLC adenocarcinoma | (DepMap join) |
| NCI-H1666 | CVCL_1485 | low | NSCLC | BRAF G466V |
| NCI-H838 | CVCL_1594 | low | NSCLC | (DepMap join) |
| NCI-H2110 | **CVCL_1530** *(was CVCL_1543)* | medium | NSCLC | (DepMap join) |

⚠ The three bolded IDs were swapped in the raw research and **corrected here** — the wrong IDs pointed at *different* cell lines (CVCL_1535 = NCI-H2170, CVCL_1496 = NCI-H1793, CVCL_1543 = NCI-H2228), which would attach the wrong genotype on a DepMap join. SCLC is absent from LINCS.

---

## Per-dataset detail

### Tahoe-100M (Vevo / Arc Virtual Cell Atlas)

- **Scale:** ~95.6M cells (preprint: 50 lines, 47 post-QC; 379 drugs; 1,135 drug-dose conditions; 52,886 cell-line × drug × dose conditions; median 1,287 cells/condition).
- **27 lung lines** (all `organ='Lung'`): A549, A-427, Calu-1, EKVX, HOP-62, HOP-92, LU65, LU99, SW 900, SW 1573, NCI-H23, NCI-H358, NCI-H460, NCI-H596, NCI-H661, NCI-H1155, NCI-H1299, NCI-H1373, NCI-H1385, NCI-H1573, NCI-H1792, NCI-H2030, NCI-H2087, NCI-H2122, NCI-H2347 (25 NSCLC) + **SHP-77, SW 1271** (2 SCLC).
- **Mutations — BUNDLED (driver-only):** `cell_line_metadata` ships `Driver_Gene_Symbol`, `Driver_VarType`, `Driver_VarZyg`, `Driver_ProtEffect_or_CdnaEffect`, `Driver_Mech_InferDM`, `Driver_GeneType_DM`, plus `Cell_ID_DepMap` (ACH-) and `Cell_ID_Cellosaur` (CVCL-). This is a *curated driver list*, not the full somatic call set — full SNV/CNV needs an external DepMap join (release not pinned by Tahoe).
- **Drugs:** 379 distinct (`drug_metadata`, verified via HF datasets-server `num_rows_total=379`), all with `canonical_smiles` + `pubchem_cid`. Doses encoded in `sample_metadata.drugname_drugconc` as `[(drug, conc, 'uM')]`; single-agent only; ~3 doses (~50 nM / 500 nM / 5 µM).
- **Access:** [HuggingFace tahoebio/Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M) (CC0, no auth). Parquet configs (`expression_data` 1.28 TB, `obs_metadata` 19.7 GB, `pseudobulk_differential_expression` 451 GB, small metadata tables) + 14 per-plate h5ad (~23 GB each) via Arc. **Practical training subset:** one plate h5ad or sharded parquet.
- **⚠ Verification corrections:**
  - Total HF footprint is **~1.75 TB**, NOT 21 TB — the `obs_metadata` figure is **19.7 GB** (mis-read as TB).
  - **SW 1573** = NSCLC **adenocarcinoma** (CVCL_1720), not "alveolar".
  - Use **379 drugs** or **1,135 drug-dose** consistently; ignore the "1,100/1,200" marketing numbers.

### sci-Plex 3 (Srivatsan et al., Science 2020)

- **Lung lines:** **1** — A549 (CVCL_0023). MCF7 (breast) and K562 (leukemia) are the other two lines, both non-lung.
- **Mutations — not bundled.** External DepMap join; with one lung line the genotype is fixed.
- **Drugs:** **188** compounds (Science abstract / Fig. 3; confirmed in scPerturb + pertpy). 4 doses (10 nM / 100 nM / 1 µM / 10 µM) ×2; single-agent. ~290k post-QC cells. SMILES not in obs — deterministic lookup via Selleck catalog → PubChem (chemCPA's published preprocessing does this for all 188).
- **Access:** [Zenodo 13350497](https://zenodo.org/records/13350497) `SrivatsanTrapnell2020_sciplex3.h5ad` (~2.5 GB, CC-BY-4.0). Raw: GEO **GSM4150378**.
- **Credibility:** high.

### sci-Plex 2 (Srivatsan et al., Science 2020 — pilot)

- **Lung lines:** **1** — A549.
- **Mutations — not bundled.**
- **Drugs:** **4** — BMS-345541 (IKK), dexamethasone (GR agonist), nutlin-3a (MDM2), vorinostat/SAHA (HDAC). Single-agent; dense **7-point dose curve** (paper) / 8 levels incl. vehicle (analysis notebook); triplicate. SMILES via PubChem.
- **Access:** [Zenodo 13350497](https://zenodo.org/records/13350497) `SrivatsanTrapnell2020_sciplex2.h5ad` (145 MB, CC-BY-4.0). Raw: GEO **GSM4150377**.
- **⚠ Verification correction:** the single accession is **GSM4150377** — the GSM4150376–79 range spans sci-Plex 1–4, not sci-Plex 2 alone.

### combo-sciplex (Lotfollahi et al., MSB 2023)

- **Lung lines:** **1** — A549. (This is the CPA combo benchmark used by [combosciplex.ipynb](combosciplex.ipynb).)
- **Mutations — not bundled;** A549-only → mutation conditioning is a single constant covariate.
- **Drugs:** MSB paper used 13 sci-Plex compounds to design **32 conditions** (1 DMSO + **6 single** + **25 pairwise combos**) in A549. Processed AnnData exposes ~17 unique CHEMBL IDs across single+combo labels. **1 µM only** → the dose-response head collapses. SMILES bundled (`obs.smiles_rdkit`).
- **Access:** [Google Drive h5ad](https://drive.google.com/uc?export=download&id=1RRV0_qYKGTvD3oCklKfoZQFYqKJy4l6t) (~0.5–1 GB; 63,378 cells × 5,000 HVG). Raw: GEO GSE206741.
- **Credibility:** high.

### LINCS L1000 / CMap LINCS 2020 (beta)

- **Lung lines:** **~8 NSCLC**, SCLC absent. High-confidence: **A549** (CVCL_0023), **HCC515** (CVCL_5136), **NCI-H1299** (CVCL_0060). Medium/low: NCI-H2073, NCI-H1819, NCI-H1666 (CVCL_1485), NCI-H838 (CVCL_1594), NCI-H2110.
- **Mutations — not bundled.** Standard practice: join DepMap/CCLE via `cell_iname` / `ccle_name` in `cellinfo_beta.txt`. Full panel achievable.
- **Drugs:** ~33,609 headline unique compounds; **~12,487** have ≥1 trt_cp level-5 signature (the ML-usable set, per CLUE dashboard + Bioconductor `signatureSearchData`). SMILES in `compoundinfo_beta` (~95% coverage). Dose + time in `siginfo_beta` (`pert_idose`, `pert_itime`). Single-perturbagen. **Bulk pseudo-bulk** (not single-cell): 978 directly-measured landmark genes + ~11,350 inferred.
- **Access:** [CLUE.io data dashboard](https://clue.io/releases/data-dashboard) — GCTX (HDF5) + TSV metadata; level-5 trt_cp ~30 GB. GEO mirrors: [GSE92742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742) (Phase I), [GSE70138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138) (Phase II). **Academic-only** (commercial restricted).
- **⚠ Verification corrections — Cellosaurus IDs to FIX before any DepMap join:** NCI-H2073 → **CVCL_1521** (not CVCL_1535 = NCI-H2170), NCI-H1819 → **CVCL_1497** (not CVCL_1496 = NCI-H1793), NCI-H2110 → **CVCL_1530** (not CVCL_1543 = NCI-H2228). The cell-name lung classification is correct; only the IDs were swapped.

---

## Recommended roles in the project

| Dataset | Role | Why |
|---|---|---|
| **Tahoe-100M** | **PRIMARY training corpus** | Only dataset with multiple lung lines + bundled mutations + 379 SMILES-resolved single-agent drugs + dose. |
| **sci-Plex 3** | **Augmentation + dose-curve regularizer** | A549 overlaps Tahoe (cross-dataset anchor); 188 compounds expand chemistry; clean 4-point dose ladder. |
| **sci-Plex 2** | **Validation / dose unit test** | 4 well-characterized MoAs + dense 7-point dose curve → verify the dose head learns monotone curves. |
| **combo-sciplex** | **Held-out combinatorial benchmark** | Mutation-degenerate; keep only to exercise `max_comb_len=2` and reuse CPA's combo OOD splits. |
| **LINCS L1000** | **Deferred to Phase 2+** (encoder pretraining + external validation) | ~12k compounds = biggest chemistry, but bulk pseudo-bulk; pretrain the SMILES encoder, transfer to Tahoe — don't co-train bulk+single-cell in one batch. |

---

## Combined-dataset harmonization strategy

### Gene IDs — canonical key = Ensembl (pin one release, e.g. 110)
- Tahoe: `gene_metadata.token_id → ensembl_id`.
- scPerturb h5ads (sci-Plex 2/3, combo): already Ensembl in `var`.
- LINCS: `geneinfo_beta.txt` Entrez → Ensembl via HGNC; flag the 978 *measured* vs ~11k *inferred* genes in a `var` column.
- Co-train on the **intersection** (~18–20k protein-coding without LINCS; ~12k with LINCS, of which only 978 are reliable → mask/weight the reconstruction loss to landmarks).

### Drugs — dedup by InChIKey
- Build `drug_registry.parquet` keyed by **InChIKey** (computed from RDKit-canonical SMILES; pin RDKit version). Columns: InChIKey, canonical SMILES, PubChem CID, ChEMBL ID, source datasets, native IDs.
- Tahoe + combo bundle SMILES; sci-Plex 3 via Selleck→PubChem; LINCS via `compoundinfo_beta` (drop biologicals/peptides without SMILES).

### Mutations — DepMap 25Q2 join
- `cell_line_genotype.parquet`, one row per CVCL: (i) Tahoe driver list, (ii) DepMap **25Q2** `OmicsSomaticMutations` one-hot for a curated lung-driver set (KRAS, EGFR, ALK, ROS1, BRAF, MET, RET, NTRK1/2/3, ERBB2, NF1, TP53, STK11, KEAP1, CDKN2A, RB1, PIK3CA, SMARCA4, NRAS, MYC), (iii) `OmicsCNGene` CN log2 for the same set.
- For name-only datasets: name → CVCL (Cellosaurus) → ACH (Cellosaurus DepMap cross-ref). **Apply the LINCS ID corrections above first.**
- Settle on **driver-gene one-hot** as the uniform harmonization target across datasets.

---

## Risks

- **Bulk vs single-cell** (LINCS vs others): never co-train in one batch — pretrain encoder on LINCS, fine-tune on Tahoe.
- **Dose-range mismatch**: Tahoe 3-pt, sci-Plex 3 4-pt, sci-Plex 2 7-pt, combo 1-pt (collapsed), LINCS sparse → unify on `log10(µM)`.
- **Time mismatch**: all 24 h except LINCS (6 h + 24 h) → restrict LINCS to 24 h or condition on time.
- **Platform/batch**: Parse Mosaic vs sci-RNA-seq2/3 vs Luminex L1000 → explicit dataset/plate covariates + pre-correction.
- **Control heterogeneity**: DMSO / ethanol / CHEMBL504 / ctl_vector → unify to `is_control` + vehicle-type.
- **Single-lung-genotype datasets** (sci-Plex, combo) can't test mutation generalization — validation/benchmark only.
- **SCLC under-represented**: only SHP-77 + SW 1271 (Tahoe); held-out SCLC has low statistical power.
- **License heterogeneity**: Tahoe CC0, scPerturb CC-BY-4.0, LINCS academic-only → track per-row provenance.
- **Tahoe cell-line identity is barcode-demultiplexed** → small misassignment rate possible; QC against expected driver expression.
- **Tahoe plate 14** is a held-out duplicate of plate 6 → exclude from training shards.

---

## Primary sources

**Tahoe-100M:** [HF dataset card](https://huggingface.co/datasets/tahoebio/Tahoe-100M) · [bioRxiv 2025.02.20.639398](https://www.biorxiv.org/content/10.1101/2025.02.20.639398v1) · [Arc Virtual Cell Atlas](https://github.com/ArcInstitute/arc-virtual-cell-atlas/blob/main/tahoe-100M/README.md)
**sci-Plex 2 & 3:** [Srivatsan et al., Science 2020](https://www.science.org/doi/10.1126/science.aax6234) · [GEO GSE139944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139944) · [scPerturb Zenodo 13350497](https://zenodo.org/records/13350497) · [scPerturb, Nat Methods 2024](https://www.nature.com/articles/s41592-023-02144-y)
**combo-sciplex:** [Lotfollahi et al., MSB 2023](https://www.embopress.org/doi/full/10.15252/msb.202211517) · [GEO GSE206741](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206741) · [CPA tutorial](https://cpa-tools.readthedocs.io/en/latest/tutorials/combosciplex.html)
**LINCS L1000:** [CLUE.io dashboard](https://clue.io/releases/data-dashboard) · [Subramanian et al., Cell 2017](https://www.cell.com/cell/fulltext/S0092-8674(17)31309-0) · [GSE92742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742) · [GSE70138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138)
**Cell line IDs:** [Cellosaurus](https://www.cellosaurus.org/) · **DepMap** (mutation join): [depmap.org/portal](https://depmap.org/portal/data_page/?tab=allData)
