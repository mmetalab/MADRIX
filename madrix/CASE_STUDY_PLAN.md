# Case-study plan — drug-response predictions in lung cancer (A549)

> **Status note (2026-07-07).** Historical case-study plan. The sci-Plex OOD case-study outputs have been exported under `results/figures/supplementary/` and re-exported where relevant under `results/figures/supplementary/`; current headline values are tracked in `RESULTS_VERIFICATION.md`.

A focused, figure-driven case study that demonstrates the chemCPA model by showing **well-predicted, lung-cancer-relevant drugs**, their predicted vs. true responses, and the **biological / clinical interpretation** for KRAS-mutant NSCLC. Builds on the converged sci-Plex 3 A549 model ([PLAN.md](PLAN.md)).

## Goal
Tell a credible "the model works, and here's why it matters for lung cancer" story:
1. The model reproduces the transcriptomic response of a lung cancer line (A549) to drugs.
2. It generalizes to **held-out (OOD) drugs** it never saw — the basis for *in-silico* screening.
3. The predicted gene programs are **mechanistically correct** (map to the drug's known MoA / lung-cancer pathways).
4. It predicts **dose-response**, enabling counterfactual "what dose / what drug" queries.

## Why A549 is the right canvas
A549 is a **KRAS G12S, STK11-loss, CDKN2A-loss NSCLC adenocarcinoma** line — the dominant NSCLC driver genotype. Predicting its drug responses is directly relevant to lung-cancer therapeutic screening.

## Drug selection (grounded in the template run; re-confirm on the converged model)
Three tiers, chosen for lung relevance × prediction quality × OOD status. (`r2_lfc` = top-20 logFC R², template 15-epoch model — final selection re-ranked after Phase C.)

**Tier 1 — star OOD successes (epigenetic therapy, strong learnable signatures):**
| Drug | MoA | Split | template r2_lfc | Lung-cancer angle |
|---|---|---|---|---|
| **Givinostat (ITF2357)** | HDAC inhibitor | **ood** | **0.87** | HDAC-i, NSCLC epigenetic-therapy class |
| **Belinostat (PXD101)** | HDAC inhibitor | **ood** | 0.69 | approved HDAC-i, NSCLC trials |
| Dacinostat (LAQ824) | HDAC inhibitor | ood | 0.65 | epigenetic |

→ headline: **the model predicts unseen HDAC inhibitors' responses** (OOD generalization).

**Tier 2 — archived (legacy supplementary only):**
| Drug | MoA | Split | template r2_lfc | Note |
|---|---|---|---|---|
| Trametinib (GSK1120212) | MEK1/2 inhibitor | **ood** | −0.94 (template) | Removed from main story; see legacy `fig_cs3_trametinib_kras` |

→ main-text case studies now emphasize **OOD HDAC class generalization** (Pracinostat, Dacinostat, Givinostat) plus `fig_cs4` counterfactual screen.

**Tier 3 — KRAS-supportive / proteostasis (context):**
| Drug | MoA | Split | Lung-cancer angle |
|---|---|---|---|
| Tanespimycin (17-AAG) | HSP90 inhibitor | ood | HSP90 buffers KRAS-mutant proteostasis |
| Temsirolimus | mTOR inhibitor | valid | PI3K/mTOR axis (STK11-loss context) |
| Alisertib (MLN8237) | Aurora-A inhibitor | train | mitotic vulnerability |

## Per-drug analysis (what each featured drug shows)
At the drug's most informative dose (typically 10 µM):
1. **Predicted vs true mean** expression over top-N DEGs — scatter on the y=x line, with r2_mean.
2. **Predicted vs true log-fold-change** for the top DEGs — does the model get the *direction & magnitude* right? Bar/scatter, with r2_lfc.
3. **Mechanistic check** — are the top predicted DEGs the *expected* genes for the MoA?
   - HDAC-i → `CDKN1A`(p21), `HIST1*`, `GADD45A`, cell-cycle down.
   - MEK-i (Trametinib) → MAPK transcriptional output down: `DUSP4/6`, `SPRY2/4`, `ETV4/5`, `PHLDA1`.
   - HSP90-i → heat-shock response up: `HSPA1A/B`, `DNAJ*`.
4. **Dose-response** — predicted vs true response magnitude (or a marker-gene/pathway score) across 10/100/1,000/10,000 nM.

## Figures (Nature style, indexed `cs1…`)
- **fig_cs1_leaderboard** — lung-relevant drugs ranked by converged `r2_lfc`, coloured by MoA, OOD marked → which drugs the model predicts well, framed by lung relevance.
- **fig_cs2_hdac_ood** — deep dive on the star OOD HDAC inhibitor (Givinostat/Belinostat): (a) pred-vs-true mean, (b) pred-vs-true top-DEG logFC, (c) dose-response, (d) top-DEG mechanism annotation.
- **fig_cs3_trametinib_kras** — the clinical MEK-i / KRAS case: same 4 panels, with MAPK-target genes highlighted; honest readout.
- **fig_cs4_counterfactual** — generative application: predict A549's response to (i) a held-out drug and (ii) a held-out/intermediate dose, vs. the true held-out cells → "in-silico screen" demonstration.

Each figure gets a `*_caption.md` with caption + detailed workflow + Results (same format as the Phase-D figures).

## Lung-cancer narrative (the story the figures tell)
1. A549 (KRAS-mut NSCLC) baseline → model predicts drug responses (fig cs1).
2. For **unseen** epigenetic drugs (HDAC-i), predictions are accurate and **mechanistically correct** (fig cs2) → the model captures real biology, not memorization.
3. For the **clinically pivotal KRAS→MEK** axis (Trametinib), we report performance honestly and interpret via MAPK-target genes (fig cs3).
4. The model answers **counterfactual** "what if" queries — unseen drug/dose — the core of *in-silico* lung-cancer drug screening (fig cs4).

## Implementation
- Notebook: `madrix/notebooks/04_case_study.ipynb`.
- **Depends on the converged Phase-C model** (`lightning_logs/sciplex3_a549_molformer`) — predictions must come from the trained model, not the template. Until then, the notebook can run on the template model to validate the figure code.
- Reuse: `model.predict` → `obsm['CPA_pred']`; DEGs from `uns['rank_genes_groups_cov']`; gene symbols from `adata.var['gene_symbol']` for mechanistic annotation; metrics from `results/metrics.csv` for the leaderboard.
- Gene-symbol mapping: the prep h5ad var is Ensembl-indexed but retains `gene_symbol` (from Tahoe? no — sci-Plex var has symbols). Confirm a symbol column exists for MoA annotation; if absent, map Ensembl→symbol.

## Verification
- Each featured drug's predicted top-DEGs overlap the true top-DEGs (Jaccard) and include ≥1 expected MoA gene.
- Leaderboard reproduces `metrics.csv` ordering.
- Counterfactual: predicted held-out-dose response correlates with true held-out cells (r2 > 0).
- Notebook executes end-to-end in the `cpa` env; figures saved to `results/figures/` with captions.

## Resolved choices
1. Featured drugs: **Pracinostat, Dacinostat, and Givinostat (OOD HDAC-i)** are the main exemplars, with leaderboard and counterfactual/screen views. **Trametinib** demoted to legacy supplementary (`fig_cs3`).
2. Counterfactual focus: held-out-drug and effect-magnitude screening views are retained in the exported result set.
3. Current figures use the converged sci-Plex model outputs; template-model language is historical only.
