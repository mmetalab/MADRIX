import importlib
import pkgutil
from pathlib import Path

import numpy as np
import torch

from madrix import MutationEmbedding, ordered_mutation_matrix
import madrix.scripts


ROOT = Path(__file__).resolve().parents[1]


def test_mutation_embedding_public_interface():
    matrix = ordered_mutation_matrix(
        {"line_b": 0, "line_a": 1},
        {"line_a": np.array([1.0, 0.0]), "line_b": np.array([0.0, 1.0])},
        2,
    )
    np.testing.assert_array_equal(matrix, np.array([[0.0, 1.0], [1.0, 0.0]]))
    embedding = MutationEmbedding(matrix, n_latent=3, hidden=0)
    assert embedding(torch.tensor([0, 1])).shape == (2, 3)


def test_madrix_has_no_loose_scripts():
    loose = sorted(
        path.name
        for path in (ROOT / "madrix").glob("*.py")
        if path.name != "__init__.py"
    )
    assert loose == []


def test_all_script_modules_import_without_repository_outputs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    names = sorted(
        module.name
        for module in pkgutil.walk_packages(madrix.scripts.__path__, madrix.scripts.__name__ + ".")
    )
    for name in names:
        importlib.import_module(name)
    assert list(tmp_path.iterdir()) == []


def test_training_cli_defaults_are_outside_canonical_results():
    from madrix.scripts.modeling.run_perline import build_parser as perline_parser
    from madrix.scripts.modeling.run_transfer_matrix import build_parser as transfer_parser

    perline = perline_parser().parse_args([])
    transfer = transfer_parser().parse_args([])
    assert "madrix/results" not in str(perline.output_dir)
    assert "madrix/results" not in str(perline.embedding_cache)
    assert "madrix/results" not in str(transfer.output)
    assert "madrix/results" not in str(transfer.embedding_cache)
