# Upstream CPA provenance and citation

MADRIX vendors the `cpa` Python package so the supported public import remains
`import cpa`. The upstream project is the Compositional Perturbation Autoencoder
maintained by Theis Lab:

- Source: <https://github.com/theislab/cpa>
- Paper: <https://doi.org/10.15252/msb.202211517>
- PubMed: <https://pubmed.ncbi.nlm.nih.gov/37154091/>
- Open-access article: <https://pmc.ncbi.nlm.nih.gov/articles/PMC10258562/>

The upstream paper describes CPA as a compositional, interpretable single-cell
response model for perturbations, dosages, covariates, and unseen combinations.
MADRIX retains that model interface and adds mutation-derived context features
for the workflows in this repository.

## Citation

Please cite the original CPA article when using the vendored model:

```bibtex
@article{lotfollahi2023predicting,
  title   = {Predicting cellular responses to complex perturbations in high-throughput screens},
  author  = {Lotfollahi, Mohammad and Klimovskaia Susmelj, Anna and De Donno, Carlo and others},
  journal = {Molecular Systems Biology},
  volume  = {19},
  number  = {6},
  pages   = {e11517},
  year    = {2023},
  doi     = {10.15252/msb.202211517}
}
```

The upstream repository identifies its code license as BSD-3-Clause. This
repository's top-level `LICENSE` covers MADRIX-authored material; users should
preserve upstream notices and satisfy both applicable licenses when
redistributing the vendored CPA code or derivatives.
