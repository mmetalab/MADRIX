# MADRIX

**Mutational-Aware Drug Response Inference for transcriptomic eXpression**

MADRIX is a mutation-aware generative modeling project for predicting drug-induced transcriptional responses across lung-cancer mutational backgrounds.

## Introduction

Lung cancer remains the leading cause of cancer-related deaths worldwide, accounting for nearly 2.5 million new cases and 1.8 million deaths annually. This persistent lethality is partly driven by substantial molecular and phenotypic heterogeneity across patients. Recurrent driver and co-occurring alterations, including mutations in *KRAS*, *EGFR*, *KEAP1* and other oncogenic or tumor-suppressive genes, define molecularly distinct subtypes of lung cancer with divergent therapeutic vulnerabilities, resistance mechanisms, and clinical outcomes. Oncogenic mutations reshape transcriptional programs, signaling pathway dependencies, and adaptive resistance networks, meaning that the same compound may induce distinct phenotypic consequences across different mutational backgrounds. Therefore, there is a growing need for mutation-aware phenotypic drug discovery strategies that can connect genetic context with drug-induced transcriptional responses.

Transcriptome-guided phenotypic drug discovery provides a promising framework for this challenge. By measuring or predicting whole-profile gene expression changes after perturbation, this approach can identify compounds that shift tumor cells toward desired therapeutic states, such as growth suppression, pathway inhibition, or reversal of malignant transcriptional programs. However, exhaustive experimental profiling of lung cancer cell lines across all combinations of drugs, doses, exposure times, and mutation backgrounds remains impractical. Computational perturbation modeling, as a result, has emerged as an effective tool. By analyzing genetic perturbation data from large-scale biological datasets, researchers are able to create models that can characterize drug–gene interactions and predict patient responses. This allows specific compounds to be prioritized for experimental validation or repurposed for alternative uses, potentially saving decades of research and billions of dollars. Lung cancer is particularly suited for this method due to its diverse mutations and highly variable patient outcomes.

Recent deep-learning approaches, including the compositional perturbation autoencoder (CPA), chemCPA, and PRnet, have demonstrated the potential to predict drug-induced transcriptional responses under different cellular contexts, dosages, or even unseen chemical perturbations. CPA models transcriptional responses across perturbations and covariates such as dose, time, and cell type, whereas chemCPA extends this idea toward unseen compounds using chemical representations. PRnet further highlights the feasibility of predicting transcriptional responses to novel chemical perturbations at bulk and single-cell levels. Although pharmacogenomic studies have established strong links between cancer genomic alterations and drug sensitivity, most existing models predict scalar drug response endpoints such as IC₅₀ or AUC rather than mutation-conditioned transcriptional phenotypes after perturbation. In parallel, recent perturbation prediction models such as CPA and chemCPA have enabled *in silico* prediction of drug-induced gene expression responses across cell types, doses and compounds, but they are not specifically designed to model how lung cancer driver mutations reshape drug-induced transcriptional states. This leaves a critical gap for mutation-aware phenotypic drug discovery in lung cancer.

In this study, we developed **MADRIX**, a mutation-aware generative model that predicts drug response given different mutation status.

## Repository layout

| Path | Role |
|---|---|
| [`madrix/`](madrix/) | Research code: training, evaluation, mutation embedding, manuscript figures |
| [`cpa/`](cpa/) | Vendored upstream [CPA](https://github.com/theislab/cpa) library (`import cpa`); MADRIX builds on CPA |
| [`exploration/`](exploration/) | Data-exploration figure reproduction (E1–E3) |
| [`datasets/`](datasets/) | Local AnnData / drug features (**not uploaded**; see `.gitignore`) |
| [`docs/`](docs/) | Tutorials and notes; upstream CPA docs retained under `docs/` |

## Getting started

- **Project status:** [`madrix/PROJECT_STATUS.md`](madrix/PROJECT_STATUS.md)
- **Progress log:** [`madrix/PROJECT_LOG.md`](madrix/PROJECT_LOG.md)
- **Exploration figures:** [`exploration/README.md`](exploration/README.md)

Rebuild exploration figures (requires local datasets):

```bash
python exploration/build_all.py
```

Browse data-exploration paths and figures:

```bash
jupyter notebook exploration/visualize_exploration.ipynb
```

Rebuild modeling summary and browse evaluation metrics + manuscript figures:

```bash
python madrix/build_modeling_summary.py
jupyter notebook madrix/visualize_modeling_results.ipynb
```

Install the vendored CPA package in editable mode (same env as training):

```bash
pip install -e .
```

## Data note

Large files (`.h5ad`, checkpoints, caches) are gitignored. Expected local inputs are summarized in [`datasets/README.md`](datasets/README.md).

## Upstream CPA

MADRIX uses the Compositional Perturbation Autoencoder as its modeling backbone. Upstream install/tutorials: [`docs/upstream_cpa.md`](docs/upstream_cpa.md).

If CPA is helpful in your research, please cite:

```bibtex
@article{lotfollahi2023predicting,
  title={Predicting cellular responses to complex perturbations in high-throughput screens},
  author={Lotfollahi, Mohammad and Klimovskaia Susmelj, Anna and De Donno, Carlo and Hetzel, Leon and Ji, Yuge and Ibarra, Ignacio L and Srivatsan, Sanjay R and Naghipourfar, Mohsen and Daza, Riza M and Martin, Beth and others},
  journal={Molecular Systems Biology},
  pages={e11517},
  year={2023}
}
```
