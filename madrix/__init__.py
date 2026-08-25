"""Public MADRIX model interface."""

from .scripts.common.mutation_embedding import MutationEmbedding, ordered_mutation_matrix

__all__ = ["MutationEmbedding", "ordered_mutation_matrix"]
