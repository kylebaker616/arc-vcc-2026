"""Write count chunks as CSR shards and combine them without densifying.

Each shard is one context-target block. Combination stacks those blocks in
manifest order and keeps the accumulator sparse.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from vcc26.errors import ContractError
from vcc26.io.challenge_contract import OBS_CONTEXT, OBS_TARGET_GENE, assert_prediction_matrix

OBS_COLUMNS = (OBS_CONTEXT, OBS_TARGET_GENE)


def as_count_csr(matrix: sparse.spmatrix | np.ndarray) -> sparse.csr_matrix:
    csr = matrix if sparse.isspmatrix_csr(matrix) else sparse.csr_matrix(matrix)
    if csr.data.size:
        as_float = np.asarray(csr.data, dtype=np.float64)
        if not np.isfinite(as_float).all():
            raise ContractError("counts contain NaN or non-finite values")
    if not np.issubdtype(csr.dtype, np.integer):
        raise ContractError("raw counts must use an integer dtype")
    counts = csr.astype(np.int32, copy=True)
    counts.eliminate_zeros()
    counts.sort_indices()
    return counts


def assert_count_matrix(
    matrix: sparse.spmatrix,
    target_genes: Sequence[str],
    *,
    n_genes: int,
) -> None:
    if not sparse.isspmatrix_csr(matrix):
        raise ContractError("prediction matrix must be CSR sparse")
    if matrix.data.size:
        as_float = np.asarray(matrix.data, dtype=np.float64)
        if not np.isfinite(as_float).all():
            raise ContractError("counts contain NaN or non-finite values")
    assert_prediction_matrix(matrix, target_genes, n_genes=n_genes)
    depths = np.asarray(matrix.sum(axis=1)).ravel()
    if depths.size and np.any(depths < 1):
        raise ContractError("each predicted cell needs a positive depth")


def assert_obs(obs: pd.DataFrame, *, contexts: Sequence[str], targets: Sequence[str]) -> None:
    if tuple(obs.columns) != OBS_COLUMNS:
        raise ContractError("obs columns must be exactly context and target_gene")
    labels = tuple((str(context), str(target)) for context, target in zip(
        obs[OBS_CONTEXT].tolist(),
        obs[OBS_TARGET_GENE].tolist(),
        strict=True,
    ))
    expected = tuple((context, target) for context in contexts for target in targets)
    if not labels:
        raise ContractError("obs is empty")
    # Every row is one cell. The pair sequence must follow manifest order and
    # stay constant within each equal-sized block.
    if len(labels) % len(expected) != 0:
        raise ContractError("obs length is not a multiple of the context-target tasks")
    block = len(labels) // len(expected)
    cursor = 0
    for pair in expected:
        window = labels[cursor : cursor + block]
        if any(row != pair for row in window):
            raise ContractError("obs context and target_gene are not in manifest order")
        cursor += block


def write_shard(
    directory: Path,
    *,
    index: int,
    matrix: sparse.spmatrix | np.ndarray,
    context: str,
    target_gene: str,
    genes: Sequence[str],
) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    counts = as_count_csr(matrix)
    targets = (target_gene,) * counts.shape[0]
    assert_count_matrix(counts, targets, n_genes=len(tuple(genes)))
    if counts.shape[1] != len(tuple(genes)):
        raise ContractError("shard gene axis does not match the var names")
    stem = f"shard_{index:04d}"
    matrix_path = directory / f"{stem}.npz"
    meta_path = directory / f"{stem}.json"
    sparse.save_npz(matrix_path, counts)
    meta = {
        "index": index,
        "context": context,
        "target_gene": target_gene,
        "genes": list(genes),
        "n_cells": int(counts.shape[0]),
        "nnz": int(counts.nnz),
        "total_counts": int(counts.sum()),
    }
    meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return matrix_path


def stack_shards(
    directory: Path,
    *,
    contexts: Sequence[str],
    targets: Sequence[str],
) -> tuple[sparse.csr_matrix, pd.DataFrame, tuple[str, ...]]:
    """Stack shard files in index order. Only the sparse accumulator is retained."""

    metas = sorted(directory.glob("shard_*.json"))
    if not metas:
        raise ContractError("no count shards to combine")
    accumulator: sparse.csr_matrix | None = None
    obs_rows: list[dict[str, str]] = []
    genes: tuple[str, ...] | None = None
    for meta_path in metas:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        shard_genes = tuple(meta["genes"])
        if genes is None:
            genes = shard_genes
        elif shard_genes != genes:
            raise ContractError("shards disagree on the var axis")
        block = as_count_csr(sparse.load_npz(meta_path.with_suffix(".npz")))
        assert_count_matrix(
            block,
            (meta["target_gene"],) * block.shape[0],
            n_genes=len(genes),
        )
        if accumulator is None:
            accumulator = block
        else:
            accumulator = as_count_csr(sparse.vstack([accumulator, block], format="csr"))
        obs_rows.extend(
            {OBS_CONTEXT: meta["context"], OBS_TARGET_GENE: meta["target_gene"]}
            for _ in range(block.shape[0])
        )
        del block
    if accumulator is None or genes is None:
        raise ContractError("shard combination produced no counts")
    obs = pd.DataFrame(obs_rows, columns=list(OBS_COLUMNS))
    assert_obs(obs, contexts=contexts, targets=targets)
    assert_count_matrix(accumulator, obs[OBS_TARGET_GENE].tolist(), n_genes=len(genes))
    return accumulator, obs, genes


def combine_shards(
    directory: Path,
    out_h5ad: Path,
    *,
    contexts: Sequence[str],
    targets: Sequence[str],
) -> ad.AnnData:
    accumulator, obs, genes = stack_shards(directory, contexts=contexts, targets=targets)
    obs = obs.copy()
    obs.index = pd.Index((f"cell-{index:04d}" for index in range(len(obs))), dtype=str)
    var = pd.DataFrame(index=pd.Index(list(genes), dtype=str, name="gene_symbol"))
    stored = _anndata_matrix(accumulator)
    adata = ad.AnnData(X=stored, obs=obs, var=var)
    if tuple(adata.obs.columns) != OBS_COLUMNS:
        raise ContractError("AnnData obs columns drifted from context and target_gene")
    if tuple(adata.var_names) != genes:
        raise ContractError("var axis does not match the shard gene order")
    out_h5ad.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out_h5ad)
    return adata


def total_counts(matrix: sparse.spmatrix) -> int:
    return int(matrix.sum())


def _anndata_matrix(matrix: sparse.csr_matrix) -> sparse.csr_matrix:
    """Return the int32 CSR written into AnnData.

    Shard npz files are the canonical integer store. AnnData may upcast this
    view when it writes the file; the values stay integer.
    """

    integer = matrix.astype(np.int32, copy=True)
    integer.eliminate_zeros()
    return integer
