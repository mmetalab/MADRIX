# Project progress log

Chronological record of research progress, cleanup, and story-driven milestones.  
**Start here for ongoing work** after the 2026-07-08 documentation baseline.

| Date | Entry |
|------|-------|
| 2026-07-08 | **Documentation baseline.** Added `PROJECT_STATUS.md`, `LEGACY_INDEX.md`, root README pointer, verification gate updates. |
| 2026-07-08 | **Legacy cleanup.** Removed superseded V1 tissue results, Phase-2/2b pilot CSVs, dev V1 figure, Phase-2 notebooks, superseded Tahoe phase-2 figures, and legacy tutorial notebooks. Removed `run_phase2_fewshot.py`, `run_maynard_tissue_model.py`, `plot_maynard_tissue_figures.py`. Refocused `PROJECT_STATUS.md` on biological story. |

| 2026-07-08 | **Three-act story refinement.** Removed Trametinib from main narrative; promoted OOD HDAC exemplars (Pracinostat, Dacinostat, Givinostat). Reframed Act 2 around per-line OOD + few-shot case studies (A549, SHP-77). Rebuilt Fig 2–5 panels: per-line medians, conventional scRNA cohort views, EMT pred–obs scatter. |
| 2026-07-08 | **Figure pipeline rebuild.** Added `madrix/figures/` package (6 main + 6 supplementary modules), `metrics_contract.py`, `data_loaders.py`, `build_all.py`, `qa_report.py`, and `run_manuscript_pipeline.py` orchestrator. Deprecated legacy `plot_*.py` wrappers; captions/manifests now reference `figures/sec*.py`. |
| 2026-07-08 | **Panel-first figure redesign.** Added `figures/panels_v2/` with 25 standalone main-figure panels (literature-informed layouts), per-panel captions in `results/figures/panels/`, and `build_all_panels.py` orchestrator. |
| 2026-07-09 | **Exploration UMAP retune.** Added `exploration_umap_utils.py`; retuned E3a–d preprocessing (variance gene filter, UMAP `min_dist`/`spread`, annotated-only E3d fit) and reframed README as chemistry→genotype four-beat story. |
| 2026-07-09 | **Exploration primary cut.** Kept story-critical E1/E2a/E2b/E3a–c in `datasets/exploration/primary/`; removed supporting UMAP exports from the active tree. |
| 2026-07-09 | **Joint response mutation UMAP.** Replaced separate A549/Tahoe response panels with `fig_E3_joint_response_mutation_umap` (sci-Plex 24h + all Tahoe lines, compact UMAP). |

---

## Active biological story (2026-07-08)

**Central question:** Can a mutation- and context-aware perturbation model predict lung-cancer drug responses that are chemically generalizable, genotype-conditioned across lines, and biologically interpretable in patient tumor scRNA-seq?

**Three-act evidence chain:**

1. **Chemistry works (sci-Plex A549)** — unseen drugs predicted from structure; effect ranking is strong (OOD logFC R² 0.5599; magnitude r 0.9668). Case studies: Pracinostat/Dacinostat/Givinostat (OOD HDAC class), cs1 leaderboard, cs4 counterfactual screen.
2. **Per-line + few-shot genotype (Tahoe-15)** — per-line OOD drugs work (10/14 lines; A549 median 0.674); few-shot `MutationEmbedding` wins 58.2% of paired comparisons. Line case studies: A549, SHP-77.
3. **Patient tumors validate at program level (Maynard LOPO)** — cohort scRNA-seq characterization (Fig 4) then LOPO validation (Fig 5): Pearson ΔX 0.3732; EMT program r 0.8247; TH226 osimertinib concordance 0.4155.

---

## Open milestones

| Priority | Milestone | Status |
|----------|-----------|--------|
| 1 | Disentanglement sweep (`reg_adv`, `pen_adv`) on sci-Plex subsample | Not started |
| 2 | DepMap genotype enrichment beyond 30-driver binary panel | Not started |
| 3 | `MutationEmbedding` reload workflow documented | Not started |
| 4 | Hallmark GSEA on LOPO gene programs | Deferred |
| 5 | Clinical TKI panel (alectinib/lorlatinib) | Deferred |
| 6 | Tahoe 27-line expansion | Deferred |

---

## How to append

Add a dated row to the table at the top when you:

- finish an experiment or figure rebuild,
- change canonical metrics (re-run `verify_results_snapshot.py`),
- remove or add datasets/results,
- revise the biological story or manuscript claims.

```bash
python madrix/verify_results_snapshot.py   # after any result change
```
