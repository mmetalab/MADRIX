"""Continuous-genotype covariate for CPA, without forking the core.

`MutationEmbedding` is a drop-in replacement for the `nn.Embedding(n_lines, n_latent)`
that CPA uses for the `cell_line_id` covariate. Instead of a free per-line lookup, the
per-line latent vector is a *learned function of that line's continuous mutation vector*:

    embedding(line_id) = MLP( M[line_id] )            # M: (n_lines, mut_dim)

Same call signature as nn.Embedding (takes long ids -> (.., n_latent)), so it slots into
`model.module.covars_embeddings['cell_line_id']` with no changes to CPA's forward pass.

Why it enables held-out-line transfer: a line held out of the *training split* still has a
covariate id and a genotype row in M, so MLP(M[held_out]) produces a genotype-derived
embedding even though that line's free embedding was never trained.
"""
import numpy as np, torch, torch.nn as nn


class MutationEmbedding(nn.Module):
    def __init__(self, mut_matrix, n_latent: int, hidden: int = 64):
        super().__init__()
        M = torch.as_tensor(np.asarray(mut_matrix), dtype=torch.float32)
        self.register_buffer("M", M)
        d = M.shape[1]
        self.net = (nn.Sequential(nn.Linear(d, hidden), nn.ReLU(), nn.Linear(hidden, n_latent))
                    if hidden and hidden > 0 else nn.Linear(d, n_latent))
        # mimic nn.Embedding attributes some code paths may read
        self.embedding_dim = n_latent
        self.num_embeddings = M.shape[0]
        self.weight = None  # not an nn.Parameter; present only to avoid attribute errors

    def forward(self, ids):
        return self.net(self.M[ids.long()])


def ordered_mutation_matrix(covars_encoder_for_line, mut_by_line: dict, mut_dim: int):
    """Build the (n_lines x mut_dim) matrix ordered by CPA's covariate id.

    covars_encoder_for_line: dict {line_value: int_id}  (model.covars_encoder['cell_line_id'])
    mut_by_line: dict {line_value: 30-d np.array}
    """
    n = len(covars_encoder_for_line)
    M = np.zeros((n, mut_dim), dtype=np.float32)
    for line, idx in covars_encoder_for_line.items():
        if line in mut_by_line:
            M[idx] = mut_by_line[line]
    return M
