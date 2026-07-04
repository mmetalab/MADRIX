# Figure CS1 — leaderboard of lung-cancer-relevant drugs by prediction accuracy

**Files:** `fig_cs1_leaderboard.pdf` / `.png`
**Case study:** overview figure (precedes the CS2/CS3 deep dives and the CS4 screen; see [../CASE_STUDY_PLAN.md](../CASE_STUDY_PLAN.md)).
**Dataset:** sci-Plex 3 A549 (KRAS-mut NSCLC) · **Model:** converged chemCPA (NB) + MoLFormer 768-d embeddings.

## Caption
**Which lung-cancer-relevant drugs does chemCPA predict well in A549?**
24 drugs spanning NSCLC-relevant mechanisms (HDAC, MEK/KRAS, HSP90, mTOR, Aurora-kinase, CDK, microtubule, RTK, BET) ranked by converged log-fold-change accuracy (top-20-DEG R² at 10 µM). Bars coloured by mechanism of action; **black outline = held-out (OOD) drug**.

## Detailed workflow
1. Source: converged `cpa_training/results/metrics.csv`, rows with `n_top==20` and `dose==10000` nM.
2. Each drug is assigned a mechanism class by substring match against a curated MoA dictionary (HDAC, MEK/KRAS, HSP90, mTOR, Aurora, CDK, microtubule, RTK, BET); drugs without a lung-relevant class are dropped.
3. Drugs sorted by `r2_mean_lfc_deg`; horizontal bars coloured by MoA; OOD drugs (`split=='ood'`) drawn with a black edge.
4. matplotlib, Arial, despined; 300-dpi PNG + editable PDF.

## How to read it
Top of the chart = best-predicted. A cluster of one colour at the top means that mechanism class is predicted well; black-outlined bars high on the chart are unseen drugs the model still predicts — i.e. chemical extrapolation.

## Results (converged Phase-C model)
- **HDAC inhibitors dominate the top** (red): Pracinostat **0.96**, Dacinostat **0.93**, Givinostat **0.86**, Quisinostat ~0.83, Belinostat ~0.81 — most of them **held-out (OOD)**. The model predicts the broad, strong HDAC-i transcriptional program accurately even for drugs it never saw.
- **Aurora-kinase inhibitors** also rank high (Barasertib ~0.88, Danusertib ~0.72).
- **Worst-predicted are the subtle / pathway-specific agents** at the bottom: Alisertib (−0.36), **Trametinib (MEK/KRAS, −0.28)**, Temsirolimus (mTOR, −0.21), Alvespimycin / Tanespimycin (HSP90, ≈−0.17 / ~0).
- **Pattern:** accuracy tracks effect breadth/strength — drugs with large, broad signatures (HDAC-i) are predicted well; drugs with subtle, pathway-restricted signatures (MEK-i, HSP90-i, mTOR-i) are hard, regardless of OOD status.

**Takeaway:** the leaderboard frames the whole case study — the model is reliable for strong-signature lung-cancer drug classes (notably the HDAC-i epigenetic-therapy class, largely OOD) and weakest on the subtle KRAS→MEK axis, motivating the deep dives (CS2 vs CS3) and the next mutation/pathway-aware phase.

## Status
**Converged Phase-C model** (epoch 119). Final figure.

## Provenance
`cpa_training/notebooks/04_case_study.ipynb` (CS1 cell). Data: `cpa_training/results/metrics.csv`.
