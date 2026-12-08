# Canonical Figures_MADRIX results — Figure 4

`Figure4_generation.ipynb` regenerates the seven standalone clinical co-mutation panels corresponding to `../Figures_MADRIX/Figure4.pdf`. `tutorial_Figure4_generation.ipynb` explains that pipeline from the committed clinical tables through the Kaplan–Meier helpers, with a comment on every executable line.

| Panel | Content | Cached input |
|---|---|---|
| A | TCGA lung mutation frequency | `figure_inputs/tcga_mutation_frequency.csv` |
| B | TP53 overall-survival curves | `figure_inputs/tcga_survival_cases.csv.gz` |
| C | KRAS-mutant TP53 survival curves | `figure_inputs/tcga_survival_cases.csv.gz` |
| D | Cisplatin/carboplatin/paclitaxel survival | `figure_inputs/tcga_survival_cases.csv.gz` |
| E | Cisplatin, KRAS-mutant TP53 survival | `figure_inputs/tcga_survival_cases.csv.gz` |
| F | Cisplatin priority-gene heatmap | `figure_inputs/cisplatin_priority_gene_levels.csv` |
| G | Five priority-gene boxplot row | `figure_inputs/cisplatin_priority_gene_levels.csv` |

The case-level cache retains group assignments so cohort sizes, risk tables, and log-rank tests are reproduced offline. Outputs are written only to `figures/Figure4/panels/`.

The supported boundary is the committed processed input tables above. They were derived from TCGA/GDC mutation, clinical, drug, and cisplatin-response analyses; the superseded raw plotting branches are intentionally not part of the public package.
