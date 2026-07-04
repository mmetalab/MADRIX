# Maynard scRNA-seq story figure report

## Outputs
- `/Users/cheng.wang/Documents/GitHub/cpa/cpa_training/results/figures/cell/maynard_scrna_story.pdf`
- `/Users/cheng.wang/Documents/GitHub/cpa/cpa_training/results/figures/cell/maynard_scrna_story.tiff`
- `/Users/cheng.wang/Documents/GitHub/cpa/cpa_training/results/figures/cell/maynard_scrna_story.png`

## Cell landscape
- Cells plotted: 19,777
- Malignant cells: 3,184
- Cell-type labels plotted: 11

Cell-type counts:

| label | cells |
|---|---:|
| Macrophage | 4544 |
| Malignant | 3184 |
| T_cell | 3166 |
| Fibroblast | 2403 |
| unknown | 1520 |
| Plasma | 1228 |
| Other | 952 |
| Endothelial | 829 |
| Epithelial | 783 |
| B_cell | 614 |
| Mast | 554 |

Malignant driver counts:

| label | cells |
|---|---:|
| EGFR | 1628 |
| ALK | 1113 |
| BRAF | 385 |
| ROS1 | 28 |
| KRAS | 28 |
| unknown | 2 |

Treatment-state counts in malignant inset:

| label | cells |
|---|---:|
| TN | 633 |
| TX | 2517 |
| unknown | 34 |

## Marker genes
- Marker genes plotted: EPCAM, KRT18, SFTPA1, CD3D, NKG7, MS4A1, JCHAIN, LYZ, C1QA, COL1A1, DCN, PECAM1, VWF, TPSAB1, CPA3, TYROBP, FCER1G, IFI30
- Missing canonical markers: none

Top data-driven cell-type markers:

| group | rank | gene | score | logfoldchange | pvals_adj |
|---|---|---|---|---|---|
| Macrophage | 1 | TYROBP | 210.1 | 7.164 | 0 |
| Macrophage | 2 | FCER1G | 170.4 | 6.874 | 0 |
| Macrophage | 3 | IFI30 | 168.5 | 6.026 | 0 |
| Malignant | 1 | KRT19 | 132.3 | 6.762 | 0 |
| Malignant | 2 | CLDN4 | 122.2 | 6.944 | 0 |
| Malignant | 3 | KRT8 | 115.4 | 6.091 | 0 |
| T_cell | 1 | CD3D | 104.7 | 7.633 | 0 |
| T_cell | 2 | IL32 | 96.42 | 4.285 | 0 |
| T_cell | 3 | PTPRCAP | 81.72 | 5.021 | 0 |
| Fibroblast | 1 | CALD1 | 98.35 | 6.285 | 0 |
| Fibroblast | 2 | COL1A2 | 94.34 | 9.95 | 0 |
| Fibroblast | 3 | DCN | 92.27 | 9.703 | 0 |
| Plasma | 1 | MZB1 | 77.31 | 10.33 | 0 |
| Plasma | 2 | SSR4 | 63.21 | 4.282 | 0 |
| Plasma | 3 | DERL3 | 63.12 | 7.842 | 0 |
| Endothelial | 1 | EPAS1 | 43.21 | 4.775 | 8.574e-242 |
| Endothelial | 2 | VWF | 43.17 | 10.14 | 2.028e-211 |
| Endothelial | 3 | CLEC14A | 42.85 | 9.49 | 8.45e-211 |
| Epithelial | 1 | SLPI | 34.34 | 4.745 | 1.804e-175 |
| Epithelial | 2 | KRT18 | 30.57 | 3.465 | 4.104e-157 |
| Epithelial | 3 | CYB5A | 30.25 | 3.203 | 6.711e-149 |
| B_cell | 1 | MS4A1 | 33.23 | 8.862 | 6.093e-136 |
| B_cell | 2 | CD79A | 29.69 | 5.071 | 7.234e-127 |
| B_cell | 3 | CXCR4 | 23.12 | 3.644 | 1.201e-94 |
| Mast | 1 | TPSAB1 | 106.3 | 16.19 | 0 |
| Mast | 2 | CPA3 | 85.28 | 15.2 | 1.179e-316 |
| Mast | 3 | MS4A2 | 76.98 | 14.78 | 5.094e-294 |

Top data-driven malignant-state markers:

| group | rank | gene | score | logfoldchange | pvals_adj |
|---|---|---|---|---|---|
| Malignant | 1 | EEF2 | 18.55 | 1.663 | 4.366e-65 |
| Malignant | 2 | RNASE1 | 17.9 | 3.074 | 1.987e-60 |
| Malignant | 3 | SFTPB | 17.45 | 3.839 | 1.21e-58 |
| EMT III | 1 | S100P | 22.56 | 3.159 | 6.568e-88 |
| EMT III | 2 | MYL12A | 21.77 | 1.462 | 2.797e-79 |
| EMT III | 3 | SH3KBP1 | 21.56 | 2.339 | 1.333e-81 |
| Interferon/MHC-II (I) | 1 | OAS1 | 13.77 | 1.835 | 9.084e-34 |
| Interferon/MHC-II (I) | 2 | UBE2L6 | 13.57 | 1.621 | 3.025e-33 |
| Interferon/MHC-II (I) | 3 | HLA-E | 12.63 | 1.413 | 5.015e-29 |
| Protein maturation | 1 | PDIA3 | 12.06 | 1.058 | 6.258e-25 |
| Protein maturation | 2 | RPN2 | 11.66 | 1.207 | 5.448e-24 |
| Protein maturation | 3 | HSP90B1 | 11.48 | 1.029 | 1.861e-23 |
| Stress | 1 | JUN | 16.49 | 2.721 | 4.161e-45 |
| Stress | 2 | DNAJB1 | 14.57 | 2.494 | 2.03e-36 |
| Stress | 3 | FOS | 14.45 | 3.275 | 3.833e-36 |
| EpiSen | 1 | TACSTD2 | 9.172 | 1.698 | 2.967e-12 |
| EpiSen | 2 | MUC20 | 8.791 | 2.187 | 2.967e-12 |
| EpiSen | 3 | NCCRP1 | 8.469 | 1.999 | 1.432e-11 |
| Cell Cycle - G2/M | 1 | PTTG1 | 26.61 | 4.877 | 3.211e-68 |
| Cell Cycle - G2/M | 2 | HMGB2 | 24.63 | 4.348 | 4.743e-63 |
| Cell Cycle - G2/M | 3 | CCNB1 | 21.83 | 5.332 | 1.258e-48 |
| Hypoxia | 1 | ERO1A | 9.683 | 2.698 | 2.815e-14 |
| Hypoxia | 2 | EGLN3 | 8.538 | 2.139 | 2.691e-11 |
| Hypoxia | 3 | LDHA | 8.425 | 1.872 | 8.766e-11 |

Program genes used in malignant-state heatmap:

- **Alveolar:** SFTPA1, SFTPA2, SFTPB, NAPSA, SLC34A2
- **IFN/MHC:** ISG15, IFI6, IFITM1, HLA-DRA, HLA-DPA1, HLA-DPB1
- **EMT:** VIM, FN1, COL1A1, COL1A2, TAGLN
- **Cell cycle:** MKI67, TOP2A, PCNA, TYMS, MCM6
- **Stress:** JUN, FOS, HSPA1A, DDIT3, ATF3
- **Secreted:** MUC1, MUC5B, AGR2, CEACAM5
- **DE Cycle - G2/M:** PTTG1, HMGB2, CCNB1
- **DE EMT III:** S100P, MYL12A, SH3KBP1
- **DE EpiSen:** TACSTD2, MUC20, NCCRP1
- **DE Hypoxia:** ERO1A, EGLN3, LDHA

## Model performance and predictions

| source | metric | value |
|---|---|---|
| sciPlex | OOD mean R2 | 0.9785 |
| sciPlex | OOD logFC R2 | 0.5599 |
| Tahoe | Per-line mean R2 | 0.9245 |
| Tahoe | Per-line logFC R2 | -0.03677 |
| Tahoe | Few-shot mut. logFC R2 | -1.071 |
| Maynard | TX Pearson | 0.1605 |
| Maynard | TX top100 overlap | 0.18 |

- Prediction rows used for panel F after driver/clinical filtering: 459
- Unique drugs in panel F source table: 25
- Unique driver-state groups in panel F source table: 21

## Caveats
- UMAP coordinates are the existing 3CA coordinates (`umap1`, `umap2`), not recomputed.
- Marker expression uses raw 3CA genes; model predictions use Tahoe-harmonized V2 outputs.
- Current clean treatment-state field contains TN/TX/unknown; RD/PD are not available as clean labels in V2 obs.
- Maynard validation is program-level/observed-treatment validation, not controlled perturb-seq ground truth.
