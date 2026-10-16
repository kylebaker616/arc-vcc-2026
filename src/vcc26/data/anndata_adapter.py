"""Backed AnnData reads and an explicit refusal of Seurat RDS objects."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
from scipy import sparse

from vcc26.data.limits import DENSE_FULL_READ_MAX_BYTES
from vcc26.errors import DataError


def refuse_rds(path: Path) -> None:
    if path.suffix.lower() == ".rds":
        raise DataError(
            f"{path.name} is a Seurat/RDS object. This runtime does not parse RDS, "
            "and counts are not invented in its place"
        )


def inspect_h5ad(path: Path) -> dict[str, Any]:
    """Read shape and encoding in backed mode. The expression matrix is not densified."""

    refuse_rds(path)
    if path.suffix.lower() != ".h5ad":
        raise DataError(f"{path.name} is not an h5ad file")
    handle = ad.read_h5ad(path, backed="r")
    try:
        encoding = _encoding(path)
        obs_columns = [str(column) for column in handle.obs.columns]
        var_columns = [str(column) for column in handle.var.columns]
        return {
            "n_obs": int(handle.n_obs),
            "n_vars": int(handle.n_vars),
            "encoding": encoding,
            "obs_columns": obs_columns,
            "var_columns": var_columns,
            "backed": True,
            "matrix_loaded": False,
        }
    finally:
        file_handle = getattr(handle, "file", None)
        if file_handle is not None:
            file_handle.close()


def read_expression(
    path: Path,
    *,
    max_bytes: int = DENSE_FULL_READ_MAX_BYTES,
) -> tuple[np.ndarray, Any]:
    """Return a float64 expression matrix and the backed-closed AnnData obs/var frame.

    Sparse files are not converted with a whole-matrix ``toarray`` when the dense
    byte span exceeds ``max_bytes``. Dense pseudobulk files already stored as a
    matrix are read only inside the same cap.
    """

    refuse_rds(path)
    summary = inspect_h5ad(path)
    dense_bytes = int(summary["n_obs"]) * int(summary["n_vars"]) * 8
    if dense_bytes > max_bytes:
        raise DataError(
            f"{path.name} would densify to {dense_bytes} bytes, above the {max_bytes} byte cap"
        )
    frame = ad.read_h5ad(path)
    matrix = frame.X
    if sparse.issparse(matrix):
        matrix = matrix.toarray()
    values = np.asarray(matrix, dtype=np.float64)
    if values.ndim != 2:
        raise DataError(f"{path.name} expression is not a 2-d matrix")
    return values, frame


def _encoding(path: Path) -> str:
    with h5py.File(path, "r") as handle:
        if "X" not in handle:
            raise DataError(f"{path.name} has no X")
        node = handle["X"]
        if isinstance(node, h5py.Group):
            return "sparse"
        return "dense"
