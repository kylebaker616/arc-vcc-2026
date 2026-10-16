"""Train-only response-program projection. Holdout rows are not in the fit."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from vcc26.data.hashing import bytes_hash, file_hash
from vcc26.data.tables import ResponseTable
from vcc26.errors import DataError

N_COMPONENTS = 16


def fit_train_projection(
    tables: list[ResponseTable],
    train_contexts: tuple[str, ...],
    *,
    exclude_targets: frozenset[str],
    out_path: Path,
) -> dict[str, Any]:
    by_id = {table.context_id: table for table in tables}
    missing = [context_id for context_id in train_contexts if context_id not in by_id]
    if missing:
        raise DataError(f"projection is missing training contexts {missing}")
    illegal = [
        context_id
        for context_id in train_contexts
        if by_id[context_id].source_role != "response_supervision"
    ]
    if illegal:
        raise DataError(f"projection refused non-training contexts {illegal}")
    gene_sets = [set(by_id[context_id].genes) for context_id in train_contexts]
    axis = tuple(sorted(set.intersection(*gene_sets)))
    if len(axis) < 2:
        raise DataError("train-only projection has fewer than two shared genes")
    blocks = []
    row_contexts: list[str] = []
    row_targets: list[str] = []
    for context_id in train_contexts:
        targets, matrix = by_id[context_id].target_mean_logfc(exclude=exclude_targets)
        index = {gene: position for position, gene in enumerate(by_id[context_id].genes)}
        columns = [index[gene] for gene in axis]
        taken = matrix[:, columns]
        if not np.isfinite(taken).all():
            raise DataError(
                f"{context_id} has a missing gene inside the train intersection; "
                "it was not filled with zero"
            )
        blocks.append(taken)
        row_contexts.extend([context_id] * len(targets))
        row_targets.extend(targets)
    stacked = np.vstack(blocks)
    if exclude_targets & set(row_targets):
        raise DataError("an excluded target entered the train-only projection")
    center = stacked.mean(axis=0)
    centered = stacked - center
    components = min(N_COMPONENTS, centered.shape[0] - 1, centered.shape[1])
    if components < 1:
        raise DataError("train-only projection does not have a positive rank")
    _u, _singular, vt = np.linalg.svd(centered, full_matrices=False)
    loadings = vt[:components].T.astype(np.float32)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out_path,
        genes=np.asarray(axis),
        center=center.astype(np.float32),
        loadings=loadings,
        row_contexts=np.asarray(row_contexts),
        row_targets=np.asarray(row_targets),
    )
    return {
        "path": out_path.name,
        "sha256": file_hash(out_path),
        "n_genes": len(axis),
        "n_rows": int(stacked.shape[0]),
        "n_components": components,
        "excluded_target_count": len(exclude_targets),
        "loadings_sha256": bytes_hash(np.ascontiguousarray(loadings).tobytes()),
        "train_contexts": list(train_contexts),
        "holdout_rows_included": False,
    }
