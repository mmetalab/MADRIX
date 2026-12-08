# Canonical Figures_MADRIX results — Figure 4

`Figure4_generation.ipynb` regenerates the seven standalone clinical co-mutation panels corresponding to `../Figures_MADRIX/Figure4.pdf`. Kaplan–Meier helpers are inlined. `tutorial_Figure4_generation.ipynb` explains every executable line.

| Panel | Content | Cached input |
|---|---|---|
| A | TCGA lung mutation frequency | `figure_inputs/tcga_mutation_frequency.csv` |
| B | TP53 overall-survival curves | `figure_inputs/tcga_survival_cases.csv.gz` |
| C | KRAS-mutant TP53 survival curves | `figure_inputs/tcga_survival_cases.csv.gz` |
| D | Cisplatin/carboplatin/paclitaxel survival | `figure_inputs/tcga_survival_cases.csv.gz` |
| E | Cisplatin, KRAS-mutant TP53 survival | `figure_inputs/tcga_survival_cases.csv.gz` |
| F | Cisplatin priority-gene heatmap | `figure_inputs/cisplatin_priority_gene_levels.csv` |
| G | Five priority-gene boxplot row | `figure_inputs/cisplatin_priority_gene_levels.csv` |

Default path reads the committed caches. With `REBUILD_FROM_RAW = True`, panels A–E rebuild from local TCGA/GDC tables under `datasets/tcga_bronchus_lung/`. Panels F–G always use the frozen cisplatin priority-gene predictions. Outputs go only to `figures/Figure4/panels/`.
