"""Fresh multinomial counts around a control-relative mean.

Library size is drawn from the context's control depths. The control count
rows themselves are not an input, so they cannot be copied.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse

from vcc26.errors import ContractError
from vcc26.seed import rng

ACCEPTS_PERTURBATION_LABELS = False
MAX_CHUNK_CELLS = 64
MAX_CHUNK_GENES = 256


def sample_counts(
    mean: np.ndarray,
    library_sizes: np.ndarray,
    n_cells: int,
    seed: int,
) -> sparse.csr_matrix:
    expected = np.asarray(mean, dtype=np.float64)
    depths = np.asarray(library_sizes)
    if isinstance(n_cells, bool) or not isinstance(n_cells, int) or n_cells < 1:
        raise ContractError("n_cells must be a positive int")
    if n_cells > MAX_CHUNK_CELLS or expected.size > MAX_CHUNK_GENES:
        raise ContractError(
            "decoder chunk exceeds the local fixture cap; "
            "official 360,000-cell generation is not run here"
        )
    if expected.ndim != 1 or not np.isfinite(expected).all() or np.any(expected < 0):
        raise ContractError("decoder mean must be a finite nonnegative gene vector")
    total = float(expected.sum())
    if total <= 0:
        raise ContractError("decoder mean has no mass")
    if depths.ndim != 1 or depths.size == 0:
        raise ContractError("library sizes must be a non-empty vector")
    if not np.issubdtype(depths.dtype, np.integer):
        if np.any(depths != np.floor(depths)):
            raise ContractError("library sizes must be integers")
        depths = depths.astype(np.int64)
    if np.any(depths < 1):
        raise ContractError("library sizes must be positive")
    probabilities = expected / total
    draw = rng(seed)
    chosen = draw.choice(depths.astype(np.int64, copy=False), size=n_cells, replace=True)
    rows = np.zeros((n_cells, expected.size), dtype=np.int32)
    for index, depth in enumerate(chosen.tolist()):
        rows[index] = draw.multinomial(int(depth), probabilities)
    matrix = sparse.csr_matrix(rows)
    matrix.eliminate_zeros()
    matrix.sort_indices()
    return matrix


def chunk_seed(seed: int, index: int) -> int:
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ContractError("seed must be a nonnegative int")
    if isinstance(index, bool) or not isinstance(index, int) or index < 0:
        raise ContractError("index must be a nonnegative int")
    # A fixed stride keeps chunk streams apart without depending on process hash().
    return seed + (index + 1) * 1_000_003
