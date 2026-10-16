"""Per-context NTC calibration from a CSR H5AD, one row chunk at a time.

The retained state is gene totals, gene detection counts, gene second moments,
and the per-cell library sizes. The count matrix is not assembled.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np

from vcc26.errors import ContractError, InspectError
from vcc26.io.controls import MAX_CHUNK_BYTES, _count_problem, _row_batches, _row_sums

CONTROL_LABELS = frozenset({"non-targeting", "ntc"})
_GUIDE_FIELDS = ("ntc_id", "guide_id", "guide", "grna_id", "grna")


@dataclass(frozen=True)
class ControlCalibration:
    """Measured control moments for one context. No per-cell count rows."""

    context: str
    genes: tuple[str, ...]
    library_sizes: np.ndarray
    gene_sum: np.ndarray
    gene_sumsq: np.ndarray
    gene_nnz: np.ndarray
    n_cells: int
    counts_are_integers: bool
    guide_field: str | None
    n_guides: int | None
    guide_median_depth_cv: float | None

    @property
    def total_counts(self) -> float:
        return float(self.gene_sum.sum())

    @property
    def fraction_zero(self) -> float:
        stored = float(self.gene_nnz.sum())
        return 1.0 - stored / float(self.n_cells * len(self.genes))


def calibrate_context(
    path: Path,
    *,
    context: str,
    genes: tuple[str, ...],
    chunk_rows: int = 128,
    max_chunk_bytes: int = MAX_CHUNK_BYTES,
    control_label: str = "non-targeting",
) -> ControlCalibration:
    """Stream one official control file. ``genes`` is the required var order."""

    if chunk_rows < 1:
        raise InspectError("chunk_rows must be positive")
    if max_chunk_bytes < 1:
        raise InspectError("max_chunk_bytes must be positive")
    observed_genes, guide_labels, obs_context, obs_target = _read_obs(path, context)
    if tuple(observed_genes) != tuple(genes):
        raise ContractError(f"context {context} gene order does not match the official axis")
    allowed = set(CONTROL_LABELS)
    allowed.add(control_label.casefold())
    if any(label.casefold() not in allowed for label in obs_target):
        raise ContractError(f"context {context} controls contain a perturbed target label")
    if any(label != context for label in obs_context):
        raise ContractError(f"context {context} obs context labels do not match the manifest")
    moments = _stream_moments(
        path,
        n_genes=len(genes),
        chunk_rows=chunk_rows,
        max_chunk_bytes=max_chunk_bytes,
    )
    if moments["n_cells"] != len(obs_context):
        raise ContractError(f"context {context} obs length does not match the count matrix")
    guide_field = guide_labels[0] if guide_labels is not None else None
    labels = None if guide_labels is None else guide_labels[1]
    n_guides, guide_cv = _guide_summary(moments["library_sizes"], labels)
    return ControlCalibration(
        context=context,
        genes=tuple(genes),
        library_sizes=moments["library_sizes"],
        gene_sum=moments["gene_sum"],
        gene_sumsq=moments["gene_sumsq"],
        gene_nnz=moments["gene_nnz"],
        n_cells=moments["n_cells"],
        counts_are_integers=moments["counts_are_integers"],
        guide_field=guide_field,
        n_guides=n_guides,
        guide_median_depth_cv=guide_cv,
    )


def _read_obs(
    path: Path,
    context: str,
) -> tuple[tuple[str, ...], tuple[str, np.ndarray] | None, tuple[str, ...], tuple[str, ...]]:
    adata = ad.read_h5ad(path, backed="r")
    try:
        if not bool(getattr(adata, "isbacked", False)):
            raise InspectError(f"{path.name} did not open in backed mode")
        genes = tuple(str(gene) for gene in adata.var_names)
        if "context" not in adata.obs.columns or "target_gene" not in adata.obs.columns:
            raise ContractError(f"context {context} controls are missing context or target_gene")
        obs_context = tuple(str(value) for value in adata.obs["context"].tolist())
        obs_target = tuple(str(value) for value in adata.obs["target_gene"].tolist())
        guide_field = next((field for field in _GUIDE_FIELDS if field in adata.obs.columns), None)
        guide_labels = None
        if guide_field is not None:
            guide_labels = (
                guide_field,
                np.asarray(adata.obs[guide_field].astype(str).to_numpy()),
            )
        return genes, guide_labels, obs_context, obs_target
    finally:
        handle = getattr(adata, "file", None)
        if handle is not None:
            handle.close()


def _stream_moments(
    path: Path,
    *,
    n_genes: int,
    chunk_rows: int,
    max_chunk_bytes: int,
) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        if "X" not in handle:
            raise InspectError(f"{path.name} has no X")
        encoding = handle["X"].attrs.get("encoding-type")
        if isinstance(encoding, bytes):
            encoding = encoding.decode("utf-8")
        if str(encoding) != "csr_matrix":
            raise InspectError(f"{path.name} X encoding is {encoding}, expected csr_matrix")
        indptr = np.asarray(handle["X/indptr"][:], dtype=np.int64)
        if indptr.ndim != 1 or indptr.size < 2 or int(indptr[0]) != 0:
            raise InspectError(f"{path.name} CSR indptr is missing")
        if np.any(np.diff(indptr) < 0):
            raise InspectError(f"{path.name} CSR indptr is not monotonic")
        shape = handle["X"].attrs.get("shape")
        if shape is None or len(shape) != 2 or int(shape[1]) != n_genes:
            raise ContractError(f"{path.name} gene dimension does not match the official axis")
        n_obs = int(indptr.size - 1)
        if int(shape[0]) != n_obs:
            raise InspectError(f"{path.name} CSR shape does not match indptr")
        data_ds = handle["X/data"]
        index_ds = handle["X/indices"]
        itemsize = int(data_ds.dtype.itemsize)
        max_values = max(1, max_chunk_bytes // itemsize)
        gene_sum = np.zeros(n_genes, dtype=np.float64)
        gene_sumsq = np.zeros(n_genes, dtype=np.float64)
        gene_nnz = np.zeros(n_genes, dtype=np.int64)
        library = np.zeros(n_obs, dtype=np.int64)
        counts_ok = True
        for start, end in _row_batches(indptr, max_rows=chunk_rows, max_values=max_values):
            span_start = int(indptr[start])
            span_end = int(indptr[end])
            if (span_end - span_start) * itemsize > max_chunk_bytes:
                raise InspectError(
                    f"{path.name} CSR chunk would exceed {max_chunk_bytes} bytes; not reading it"
                )
            values = np.asarray(data_ds[span_start:span_end])
            indices = np.asarray(index_ds[span_start:span_end], dtype=np.int64)
            if indices.shape != values.shape:
                raise InspectError(f"{path.name} CSR data and indices differ in length")
            if values.size:
                problem = _count_problem(values)
                if problem is not None:
                    counts_ok = False
                if np.any(indices < 0) or np.any(indices >= n_genes):
                    raise ContractError(f"{path.name} CSR column index is outside the gene axis")
                as_float = values.astype(np.float64, copy=False)
                np.add.at(gene_sum, indices, as_float)
                np.add.at(gene_sumsq, indices, as_float * as_float)
                positive = as_float > 0
                if np.any(positive):
                    np.add.at(gene_nnz, indices[positive], 1)
            local = indptr[start : end + 1] - indptr[start]
            row_sums = _row_sums(values.astype(np.float64, copy=False), local)
            if row_sums.size and np.max(np.abs(row_sums - np.rint(row_sums))) > 1e-3:
                counts_ok = False
            library[start:end] = np.rint(row_sums).astype(np.int64)
    return {
        "n_cells": n_obs,
        "library_sizes": library,
        "gene_sum": gene_sum,
        "gene_sumsq": gene_sumsq,
        "gene_nnz": gene_nnz,
        "counts_are_integers": counts_ok,
    }


def _guide_summary(
    library_sizes: np.ndarray,
    guides: np.ndarray | None,
) -> tuple[int | None, float | None]:
    if guides is None:
        return None, None
    if guides.shape != library_sizes.shape:
        raise ContractError("guide labels do not match the control cell axis")
    medians: list[float] = []
    for guide in sorted(set(guides.tolist())):
        chosen = library_sizes[guides == guide]
        if chosen.size:
            medians.append(float(np.median(chosen)))
    if len(medians) < 2:
        return len(medians), None
    values = np.asarray(medians, dtype=np.float64)
    mean = float(values.mean())
    if mean == 0.0:
        return len(medians), None
    return len(medians), float(values.std(ddof=0) / mean)


def dispersion_summary(calibration: ControlCalibration) -> dict[str, Any]:
    """Method-of-moments NB dispersion. Sampling does not use this value."""

    mean = calibration.gene_sum / float(calibration.n_cells)
    second = calibration.gene_sumsq / float(calibration.n_cells)
    variance = np.maximum(second - mean * mean, 0.0)
    phi = np.full(mean.shape, np.nan, dtype=np.float64)
    positive = mean > 0
    phi[positive] = (variance[positive] - mean[positive]) / np.square(mean[positive])
    phi = np.where(np.isfinite(phi) & (phi < 0), 0.0, phi)
    usable = phi[np.isfinite(phi)]
    median = None if usable.size == 0 else float(np.median(usable))
    return {
        "n_genes_with_mean": int(positive.sum()),
        "median_phi": median,
        "used_for_sampling": False,
    }
