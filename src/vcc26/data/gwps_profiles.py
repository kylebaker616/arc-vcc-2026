"""Selected GWPS pseudobulk profiles. The full expression matrix is not retained."""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np

from vcc26.data.gwps import assert_not_sealed, symbol_from_label
from vcc26.data.replogle_bulk import CONTROL_SYMBOL, _gene_axis
from vcc26.data.retrieval_compare import ProfileSet
from vcc26.data.transforms import CPM_SCALE, LOG2FC_PSEUDOCOUNT_CPM
from vcc26.errors import DataError

_CHUNK_ROWS = 256


def profile_set_from_npz(path: Path, context_id: str) -> ProfileSet:
    assert_not_sealed(path)
    payload = np.load(path, allow_pickle=False)
    genes = tuple(str(gene) for gene in payload["genes"].tolist())
    labels = [str(target) for target in payload["target_gene"].tolist()]
    logfc = np.asarray(payload["logfc"], dtype=np.float64)
    if logfc.shape != (len(labels), len(genes)):
        raise DataError(f"{path.name} logfc shape does not match its labels")
    unique = tuple(sorted(set(labels)))
    grouped: dict[str, list[int]] = {target: [] for target in unique}
    for index, target in enumerate(labels):
        grouped[target].append(index)
    rows = []
    for target in unique:
        with np.errstate(all="ignore"):
            rows.append(np.nanmean(logfc[grouped[target]], axis=0))
    return ProfileSet(context_id, genes, unique, np.vstack(rows))


def gwps_profiles_for_targets(path: Path, targets: set[str]) -> tuple[ProfileSet, dict[str, int]]:
    """CPM log2 fold change for selected targets, one mean row per target.

    Control rows are the published ``core_control`` populations. Other
    non-targeting rows are excluded from both the control mean and the donors.
    """

    import anndata as ad

    frame = ad.read_h5ad(path, backed="r")
    try:
        genes = _gene_axis(frame.var)
        symbols = [symbol_from_label(str(name)) for name in frame.obs.index]
        core = frame.obs["core_control"].astype(bool).to_numpy()
        if int(core.sum()) < 1:
            raise DataError(f"{path.name} has no core-control rows")
    finally:
        frame.file.close()
    if len(symbols) != len(core):
        raise DataError(f"{path.name} obs length changed while it was open")
    control_idx = np.flatnonzero(core)
    pert_idx = np.asarray(
        [
            index
            for index, (symbol, is_core) in enumerate(zip(symbols, core, strict=True))
            if not is_core and symbol != CONTROL_SYMBOL and symbol in targets
        ],
        dtype=np.int64,
    )
    if pert_idx.size < 1:
        raise DataError(f"{path.name} has none of the requested targets")
    with h5py.File(path, "r") as handle:
        node = handle["X"]
        if not isinstance(node, h5py.Dataset):
            raise DataError(f"{path.name} X is sparse; refusing to densify the full matrix")
        if int(node.shape[1]) != len(genes):
            raise DataError(f"{path.name} gene axis does not match X")
        control = _read_rows(node, control_idx)
        pert = _read_rows(node, pert_idx)
    control_keep = _positive_rows(control)
    pert_keep = _positive_rows(pert)
    skipped = int((~pert_keep).sum())
    control = control[control_keep]
    pert = pert[pert_keep]
    pert_symbols = [
        symbols[int(index)]
        for index, keep in zip(pert_idx, pert_keep, strict=True)
        if keep
    ]
    if control.shape[0] < 1 or pert.shape[0] < 1:
        raise DataError(f"{path.name} has no positive-count rows for retrieval")
    control_mean = _cpm(control).mean(axis=0)
    logfc = np.log2(_cpm(pert) + LOG2FC_PSEUDOCOUNT_CPM) - np.log2(
        control_mean + LOG2FC_PSEUDOCOUNT_CPM
    )
    unique = tuple(sorted(set(pert_symbols)))
    grouped: dict[str, list[int]] = {target: [] for target in unique}
    for index, symbol in enumerate(pert_symbols):
        grouped[symbol].append(index)
    rows = [np.nanmean(logfc[grouped[target]], axis=0) for target in unique]
    profile = ProfileSet("replogle_k562_gwps", genes, unique, np.vstack(rows))
    return profile, {
        "control_rows_used": int(control.shape[0]),
        "perturbation_rows_used": int(pert.shape[0]),
        "perturbation_rows_skipped_nonpositive": skipped,
        "targets_loaded": len(unique),
        "full_matrix_retained": False,
    }


def _read_rows(dataset: h5py.Dataset, indices: np.ndarray) -> np.ndarray:
    indices = np.asarray(indices, dtype=np.int64)
    order = np.argsort(indices, kind="mergesort")
    ordered = indices[order]
    parts = []
    for start in range(0, ordered.size, _CHUNK_ROWS):
        block = ordered[start : start + _CHUNK_ROWS]
        parts.append(np.asarray(dataset[block.tolist()], dtype=np.float64))
    stacked = np.vstack(parts)
    restored = np.empty_like(stacked)
    restored[order] = stacked
    return restored


def _positive_rows(matrix: np.ndarray) -> np.ndarray:
    if not np.isfinite(matrix).all() or np.any(matrix < 0):
        raise DataError("selected GWPS rows are not finite and nonnegative")
    return matrix.sum(axis=1) > 0


def _cpm(matrix: np.ndarray) -> np.ndarray:
    totals = matrix.sum(axis=1, keepdims=True)
    return matrix / totals * CPM_SCALE
