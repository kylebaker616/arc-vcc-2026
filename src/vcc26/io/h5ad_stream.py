"""CSR shard assembly into one AnnData file.

Shards are one context-target block. Assembly writes the HDF5 datasets from
those blocks and keeps only one block in memory. It does not densify the
prediction matrix.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from anndata.io import write_elem
from scipy import sparse

from vcc26.errors import ContractError
from vcc26.io.challenge_contract import (
    MAX_COUNTS_PER_CELL,
    MAX_STORED_SPARSE_ENTRIES,
    OBS_CONTEXT,
    OBS_TARGET_GENE,
)
from vcc26.io.controls import _row_batches, _row_sums
from vcc26.io.csr_writer import as_count_csr, assert_count_matrix, assert_obs

DATA_CHUNK = 1_048_576


def write_task_shard(
    directory: Path,
    *,
    index: int,
    matrix: sparse.spmatrix,
    context: str,
    target_gene: str,
    n_genes: int,
) -> dict[str, Any]:
    """Write one target block and its hash. The gene list is not copied per shard."""

    directory.mkdir(parents=True, exist_ok=True)
    counts = as_count_csr(matrix)
    assert_count_matrix(
        counts,
        (target_gene,) * counts.shape[0],
        n_genes=n_genes,
    )
    if counts.shape != (counts.shape[0], n_genes):
        raise ContractError("shard gene dimension does not match the official axis")
    stem = f"shard_{index:05d}"
    matrix_path = directory / f"{stem}.npz"
    meta_path = directory / f"{stem}.json"
    sparse.save_npz(matrix_path, counts)
    meta = {
        "index": index,
        "context": context,
        "target_gene": target_gene,
        "n_cells": int(counts.shape[0]),
        "n_genes": int(counts.shape[1]),
        "nnz": int(counts.nnz),
        "total_counts": int(counts.sum()),
        "sha256": _sha256(matrix_path),
    }
    meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return meta


def finished_shard(
    directory: Path,
    *,
    index: int,
    context: str,
    target_gene: str,
    n_cells: int,
    n_genes: int,
) -> dict[str, Any] | None:
    """Return a shard record only when its file hash still matches the sidecar."""

    stem = f"shard_{index:05d}"
    meta_path = directory / f"{stem}.json"
    matrix_path = directory / f"{stem}.npz"
    if not meta_path.is_file() or not matrix_path.is_file():
        return None
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    expected = {
        "index": index,
        "context": context,
        "target_gene": target_gene,
        "n_cells": n_cells,
        "n_genes": n_genes,
    }
    for key, value in expected.items():
        if meta.get(key) != value:
            return None
    if _sha256(matrix_path) != meta.get("sha256"):
        return None
    return meta


def assemble_h5ad(
    directory: Path,
    out_h5ad: Path,
    *,
    genes: Sequence[str],
    contexts: Sequence[str],
    targets: Sequence[str],
    cells_per_target: int,
) -> dict[str, Any]:
    """Stack finished shards in task order and write a backed-readable H5AD."""

    tasks = tuple((context, target) for context in contexts for target in targets)
    if not tasks:
        raise ContractError("no context-target tasks to assemble")
    gene_axis = tuple(genes)
    metas: list[dict[str, Any]] = []
    for index, (context, target) in enumerate(tasks):
        meta = finished_shard(
            directory,
            index=index,
            context=context,
            target_gene=target,
            n_cells=cells_per_target,
            n_genes=len(gene_axis),
        )
        if meta is None:
            raise ContractError(f"shard {index} for {context} {target} is missing or stale")
        metas.append(meta)
    total_nnz = sum(int(meta["nnz"]) for meta in metas)
    n_obs = cells_per_target * len(tasks)
    if total_nnz > MAX_STORED_SPARSE_ENTRIES:
        raise ContractError("stored sparse entries exceed the official cap")
    out_h5ad.parent.mkdir(parents=True, exist_ok=True)
    indptr = np.zeros(n_obs + 1, dtype=np.int64)
    cursor = 0
    row = 0
    with h5py.File(out_h5ad, "w") as handle:
        chunk_length = min(DATA_CHUNK, max(total_nnz, 1))
        data = handle.create_dataset(
            "X/data",
            shape=(total_nnz,),
            dtype=np.int32,
            chunks=(chunk_length,),
        )
        indices = handle.create_dataset(
            "X/indices",
            shape=(total_nnz,),
            dtype=np.int32,
            chunks=(min(DATA_CHUNK, max(total_nnz, 1)),),
        )
        for meta in metas:
            block = as_count_csr(sparse.load_npz(directory / f"shard_{int(meta['index']):05d}.npz"))
            if block.shape != (cells_per_target, len(gene_axis)):
                raise ContractError("shard shape changed after it was hashed")
            if int(block.nnz) != int(meta["nnz"]):
                raise ContractError("shard nnz changed after it was hashed")
            local = np.asarray(block.indptr, dtype=np.int64)
            indptr[row + 1 : row + cells_per_target + 1] = local[1:] + cursor
            if block.nnz:
                data[cursor : cursor + block.nnz] = np.asarray(block.data, dtype=np.int32)
                indices[cursor : cursor + block.nnz] = np.asarray(block.indices, dtype=np.int32)
            cursor += int(block.nnz)
            row += cells_per_target
            del block
        if cursor != total_nnz or row != n_obs:
            raise ContractError("shard assembly lost count entries")
        handle.create_dataset("X/indptr", data=indptr)
        handle["X"].attrs["encoding-type"] = "csr_matrix"
        handle["X"].attrs["encoding-version"] = "0.1.0"
        handle["X"].attrs["shape"] = np.asarray([n_obs, len(gene_axis)], dtype=np.int64)
        obs = _obs_frame(metas, cells_per_target)
        var = pd.DataFrame(index=pd.Index(list(gene_axis), dtype=str, name="gene_symbol"))
        write_elem(handle, "obs", obs)
        write_elem(handle, "var", var)
        for name in ("layers", "obsm", "obsp", "uns", "varm", "varp"):
            group = handle.create_group(name)
            group.attrs["encoding-type"] = "dict"
            group.attrs["encoding-version"] = "0.1.0"
    return validate_prediction_h5ad(
        out_h5ad,
        genes=gene_axis,
        contexts=contexts,
        targets=targets,
        cells_per_target=cells_per_target,
    )


def validate_prediction_h5ad(
    path: Path,
    *,
    genes: Sequence[str],
    contexts: Sequence[str],
    targets: Sequence[str],
    cells_per_target: int,
) -> dict[str, Any]:
    """Check labels and stream the stored counts. The matrix is not densified."""

    gene_axis = tuple(genes)
    adata = ad.read_h5ad(path, backed="r")
    try:
        if not bool(getattr(adata, "isbacked", False)):
            raise ContractError(f"{path.name} did not open in backed mode")
        if tuple(adata.var_names) != gene_axis:
            raise ContractError("var axis does not match the official gene order")
        if tuple(adata.obs.columns) != (OBS_CONTEXT, OBS_TARGET_GENE):
            raise ContractError("obs columns must be exactly context and target_gene")
        if adata.n_obs != cells_per_target * len(contexts) * len(targets):
            raise ContractError("prediction cell count does not match the task list")
        if adata.n_vars != len(gene_axis):
            raise ContractError("prediction gene count does not match the official axis")
        assert_obs(adata.obs, contexts=contexts, targets=targets)
        obs_pairs = list(
            zip(
                adata.obs[OBS_CONTEXT].astype(str).tolist(),
                adata.obs[OBS_TARGET_GENE].astype(str).tolist(),
                strict=True,
            )
        )
    finally:
        handle = getattr(adata, "file", None)
        if handle is not None:
            handle.close()
    scanned = _scan_counts(path, n_obs=len(obs_pairs), n_genes=len(gene_axis))
    return {
        "n_obs": len(obs_pairs),
        "n_vars": len(gene_axis),
        "cells_per_target": cells_per_target,
        "n_contexts": len(tuple(contexts)),
        "n_targets": len(tuple(targets)),
        "obs_columns": [OBS_CONTEXT, OBS_TARGET_GENE],
        "context_order": list(dict.fromkeys(context for context, _target in obs_pairs)),
        "backed": True,
        "densified": False,
        **scanned,
    }


def _obs_frame(metas: Sequence[dict[str, Any]], cells_per_target: int) -> pd.DataFrame:
    n_obs = cells_per_target * len(metas)
    contexts = np.empty(n_obs, dtype=object)
    targets = np.empty(n_obs, dtype=object)
    cursor = 0
    for meta in metas:
        contexts[cursor : cursor + cells_per_target] = meta["context"]
        targets[cursor : cursor + cells_per_target] = meta["target_gene"]
        cursor += cells_per_target
    obs = pd.DataFrame({OBS_CONTEXT: contexts, OBS_TARGET_GENE: targets})
    obs.index = pd.Index((f"cell-{index:07d}" for index in range(n_obs)), dtype=str)
    return obs


def _scan_counts(path: Path, *, n_obs: int, n_genes: int) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        indptr = np.asarray(handle["X/indptr"][:], dtype=np.int64)
        if indptr.size != n_obs + 1:
            raise ContractError("prediction indptr does not match the cell count")
        data = handle["X/data"]
        nnz = int(data.shape[0])
        stored_dtype = str(data.dtype)
        if int(indptr[-1]) != nnz:
            raise ContractError("prediction indptr does not match stored entries")
        itemsize = int(data.dtype.itemsize)
        max_values = max(1, (8 * 1024 * 1024) // itemsize)
        depths = np.zeros(n_obs, dtype=np.int64)
        explicit_zeros = 0
        negative = 0
        fractional = 0
        for start, end in _row_batches(indptr, max_rows=128, max_values=max_values):
            span_start = int(indptr[start])
            span_end = int(indptr[end])
            chunk = np.asarray(data[span_start:span_end])
            if chunk.size:
                if np.issubdtype(chunk.dtype, np.floating):
                    if np.any(chunk != np.trunc(chunk)):
                        fractional += int(np.sum(chunk != np.trunc(chunk)))
                if np.any(chunk == 0):
                    explicit_zeros += int(np.sum(chunk == 0))
                if np.any(chunk < 0):
                    negative += int(np.sum(chunk < 0))
            local = indptr[start : end + 1] - indptr[start]
            depths[start:end] = np.rint(
                _row_sums(chunk.astype(np.float64, copy=False), local)
            ).astype(np.int64)
    if negative or fractional or explicit_zeros:
        raise ContractError("prediction counts are not nonnegative integers without stored zeros")
    if np.any(depths < 1):
        raise ContractError("a predicted cell has no counts")
    if np.any(depths > MAX_COUNTS_PER_CELL):
        raise ContractError(f"a cell exceeds {MAX_COUNTS_PER_CELL} total counts")
    quantiles = np.quantile(depths.astype(np.float64), (0.1, 0.25, 0.5, 0.75, 0.9))
    return {
        "nnz": nnz,
        "dtype": stored_dtype,
        "explicit_zeros": explicit_zeros,
        "negative_values": negative,
        "min_library_size": int(depths.min()),
        "max_library_size": int(depths.max()),
        "median_library_size": float(np.median(depths)),
        "library_size_quantiles": {
            f"q{quantile:g}": float(value)
            for quantile, value in zip((0.1, 0.25, 0.5, 0.75, 0.9), quantiles, strict=True)
        },
        "total_counts": int(depths.sum()),
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
