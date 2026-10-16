"""Official submission shape. Context order is whatever the phase manifest lists."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
from scipy import sparse

from vcc26.errors import ContractError

N_GENES = 18_533
N_TARGETS = 300
N_CONTEXTS = 3
CELLS_PER_TARGET = 400
N_PREDICTED_CELLS = N_TARGETS * N_CONTEXTS * CELLS_PER_TARGET
MAX_COUNTS_PER_CELL = 1_000_000
MAX_STORED_SPARSE_ENTRIES = 4_750_000_000
OBS_CONTEXT = "context"
OBS_TARGET_GENE = "target_gene"
CONTROL_ROW_LABELS = frozenset({"non-targeting", "ntc"})


def context_labels(manifest: Mapping[str, object]) -> tuple[str, ...]:
    """Return context ids in phase-manifest order.

    Alphabetical sorting is intentionally absent. Validation A/B/C and final
    D/E/F are properties of the manifest for that phase, not of the alphabet.
    """

    if not isinstance(manifest, Mapping) or "contexts" not in manifest:
        raise ContractError(
            "context labels must come from the phase manifest; alphabetical inference is refused"
        )
    raw = manifest["contexts"]
    if isinstance(raw, (str, bytes)) or not isinstance(raw, Sequence) or len(raw) == 0:
        raise ContractError("phase manifest field 'contexts' must be a non-empty sequence")
    labels = tuple(raw)
    if any(not isinstance(label, str) or not label.strip() for label in labels):
        raise ContractError("context labels must be non-empty strings")
    if len(set(labels)) != len(labels):
        raise ContractError("duplicate context labels in the phase manifest")
    return labels


def assert_official_phase(manifest: Mapping[str, object]) -> tuple[str, ...]:
    """Check official phase cardinality without reordering context labels."""

    labels = context_labels(manifest)
    if len(labels) != N_CONTEXTS:
        raise ContractError(f"official phases declare {N_CONTEXTS} contexts, found {len(labels)}")
    if "n_genes" in manifest and manifest["n_genes"] != N_GENES:
        raise ContractError(f"n_genes must be {N_GENES}")
    if "n_constructs" in manifest and manifest["n_constructs"] != N_TARGETS:
        raise ContractError(f"n_constructs must be {N_TARGETS}")
    if "cells_per_pert" in manifest and manifest["cells_per_pert"] != CELLS_PER_TARGET:
        raise ContractError(f"cells_per_pert must be {CELLS_PER_TARGET}")
    return labels


def prediction_task_order(
    manifest: Mapping[str, object],
    targets: Sequence[str],
) -> tuple[tuple[str, str], ...]:
    """Expand context x target pairs in manifest order, then given target order."""

    contexts = context_labels(manifest)
    if isinstance(targets, (str, bytes)) or not isinstance(targets, Sequence) or len(targets) == 0:
        raise ContractError("targets must be a non-empty sequence of gene symbols")
    target_tuple = tuple(targets)
    if any(not isinstance(target, str) or not target.strip() for target in target_tuple):
        raise ContractError("target labels must be non-empty strings")
    if len(set(target_tuple)) != len(target_tuple):
        raise ContractError("duplicate target labels")
    if any(target.casefold() in CONTROL_ROW_LABELS for target in target_tuple):
        raise ContractError("predictions must not include control rows")
    return tuple((context, target) for context in contexts for target in target_tuple)


def assert_gene_axis(genes: Sequence[str], *, expected_length: int = N_GENES) -> None:
    if isinstance(genes, (str, bytes)) or not isinstance(genes, Sequence):
        raise ContractError("gene axis must be a sequence of symbols")
    if len(genes) != expected_length:
        raise ContractError(f"gene axis length {len(genes)} != {expected_length}")
    if any(not isinstance(gene, str) or not gene.strip() for gene in genes):
        raise ContractError("gene symbols must be non-empty strings")
    if len(set(genes)) != len(genes):
        raise ContractError("duplicate gene symbols")


def assert_gene_order(genes: Sequence[str], official: Sequence[str]) -> None:
    """Require the official axis exactly. Reordering, including alphabetical, fails."""

    assert_gene_axis(official, expected_length=len(official))
    assert_gene_axis(genes, expected_length=len(official))
    if tuple(genes) != tuple(official):
        raise ContractError("gene order must match the official axis exactly")


def assert_prediction_matrix(
    matrix: sparse.spmatrix,
    target_genes: Sequence[str],
    *,
    n_genes: int = N_GENES,
    control_label: str = "non-targeting",
) -> None:
    """Raw nonnegative integer CSR counts, with no control rows and no stored zeros."""

    if not sparse.isspmatrix_csr(matrix):
        raise ContractError("prediction matrix must be CSR sparse")
    if matrix.shape[1] != n_genes:
        raise ContractError(f"prediction matrix has {matrix.shape[1]} genes, expected {n_genes}")
    if not np.issubdtype(matrix.dtype, np.integer):
        raise ContractError("raw counts must use an integer dtype")
    if matrix.data.size and np.any(matrix.data < 0):
        raise ContractError("raw counts must be nonnegative")
    if matrix.data.size and np.any(matrix.data == 0):
        raise ContractError("stored explicit zeros are forbidden; eliminate_zeros() is required")
    row_sums = np.asarray(matrix.sum(axis=1)).ravel()
    if np.any(row_sums > MAX_COUNTS_PER_CELL):
        raise ContractError(f"a cell exceeds {MAX_COUNTS_PER_CELL} total counts")
    if matrix.nnz > MAX_STORED_SPARSE_ENTRIES:
        raise ContractError("stored sparse entries exceed the official cap")
    if isinstance(target_genes, (str, bytes)) or len(target_genes) != matrix.shape[0]:
        raise ContractError("each predicted row needs one target_gene label")
    banned = set(CONTROL_ROW_LABELS)
    banned.add(control_label.casefold())
    if any(not isinstance(label, str) or label.casefold() in banned for label in target_genes):
        raise ContractError("predictions must not include control rows")
