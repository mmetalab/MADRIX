# Upstream CPA (Compositional Perturbation Autoencoder)

MADRIX vendors the [theislab/CPA](https://github.com/theislab/cpa) library under [`../cpa/`](../cpa/) so training code can `import cpa`. The Python package name remains **`cpa`** / PyPI **`cpa-tools`**; do not rename this package or MADRIX imports will break.

## Install

From the MADRIX repo root (editable):

```bash
pip install -e .
```

Or follow upstream instructions: [CPA installation](https://cpa-tools.readthedocs.io/en/latest/installation.html).

## Tutorials

Upstream tutorials: [CPA docs tutorials](https://cpa-tools.readthedocs.io/en/latest/tutorials/index.html).

Local copies / related notes live under [`tutorials/`](tutorials/).

## Citation

```bibtex
@article{lotfollahi2023predicting,
  title={Predicting cellular responses to complex perturbations in high-throughput screens},
  author={Lotfollahi, Mohammad and Klimovskaia Susmelj, Anna and De Donno, Carlo and Hetzel, Leon and Ji, Yuge and Ibarra, Ignacio L and Srivatsan, Sanjay R and Naghipourfar, Mohsen and Daza, Riza M and Martin, Beth and others},
  journal={Molecular Systems Biology},
  pages={e11517},
  year={2023}
}
```

MADRIX-specific genotype conditioning is implemented in [`../madrix/mutation_embedding.py`](../madrix/mutation_embedding.py), not in the upstream `cpa/` package.
