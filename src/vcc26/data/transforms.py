"""CPM and log-fold changes. Unmeasured genes stay missing, never a filled zero."""

from __future__ import annotations

import numpy as np

from vcc26.errors import DataError

CPM_SCALE = 1_000_000.0
LOG2FC_PSEUDOCOUNT_CPM = 1.0


def measured_mask(genes_present: np.ndarray) -> np.ndarray:
    """Boolean mask. False means the gene was not measured in that row."""

    mask = np.asarray(genes_present, dtype=bool)
    if mask.ndim != 1 or mask.size == 0:
        raise DataError("a measured-gene mask must be a non-empty 1-d boolean vector")
    return mask


def apply_missing_mask(values: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Copy ``values`` and set unmeasured positions to NaN.

    A stored zero is left unchanged only where ``mask`` says the gene was measured.
    """

    array = np.array(values, dtype=np.float64, copy=True)
    present = measured_mask(mask)
    if array.shape[-1] != present.shape[0]:
        raise DataError("mask length does not match the gene axis")
    array[..., ~present] = np.nan
    return array


def row_cpm(counts: np.ndarray) -> np.ndarray:
    """Counts-per-million on each row. The denominator is the measured-gene sum."""

    matrix = np.asarray(counts, dtype=np.float64)
    if matrix.ndim != 2 or matrix.shape[0] == 0 or matrix.shape[1] == 0:
        raise DataError("CPM input must be a non-empty 2-d matrix")
    if not np.isfinite(matrix).all():
        raise DataError("CPM input must be finite; missing genes are a mask, not NaN counts")
    if np.any(matrix < 0):
        raise DataError("CPM input must be nonnegative")
    totals = matrix.sum(axis=1, keepdims=True)
    if np.any(totals <= 0):
        raise DataError("a pseudobulk row summed to zero measured counts")
    return matrix / totals * CPM_SCALE


def log2_fc(pert_cpm: np.ndarray, control_cpm: np.ndarray) -> np.ndarray:
    """log2 fold change on the CPM scale with a recorded pseudocount of 1 CPM."""

    pert = np.asarray(pert_cpm, dtype=np.float64)
    control = np.asarray(control_cpm, dtype=np.float64)
    if pert.shape != control.shape or pert.ndim != 1 or pert.size == 0:
        raise DataError("log2 fold change expects matching non-empty CPM vectors")
    if not np.isfinite(pert).all() or not np.isfinite(control).all():
        raise DataError("log2 fold change CPM inputs must be finite on the measured axis")
    if np.any(pert < 0) or np.any(control < 0):
        raise DataError("CPM inputs must be nonnegative")
    return np.log2(pert + LOG2FC_PSEUDOCOUNT_CPM) - np.log2(control + LOG2FC_PSEUDOCOUNT_CPM)


def align_to_axis(
    values: np.ndarray,
    source_genes: tuple[str, ...],
    axis: tuple[str, ...],
) -> np.ndarray:
    """Place ``values`` on ``axis``. Genes absent from ``source_genes`` become NaN."""

    vector = np.asarray(values, dtype=np.float64)
    if vector.shape != (len(source_genes),):
        raise DataError("alignment values must match the source gene axis")
    if len(axis) == 0 or len(set(axis)) != len(axis):
        raise DataError("the destination gene axis must be non-empty and unique")
    out = np.full(len(axis), np.nan, dtype=np.float64)
    index = {gene: position for position, gene in enumerate(source_genes)}
    for position, gene in enumerate(axis):
        source = index.get(gene)
        if source is not None:
            out[position] = vector[source]
    return out
