"""NTC-conditioned multinomial counts for a frozen Stage-A log2 fold-change.

Library size is drawn from the context's measured control depths. Gene
probabilities start from that context's measured composition. A finite log2
fold-change is applied only on the Stage-A axis. Genes outside that axis stay
missing: they are not filled with a zero effect. After the on-axis factors are
applied, the composition is renormalized so a multinomial draw can use the
empirical depth. That renormalization is reported; it is not a second
biological prediction.

The sampler never sees control count rows, so it cannot copy them. Each dense
workspace is one chunk of at most 64 cells. The 360,000-cell matrix is not
allocated.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy import sparse

from vcc26.errors import ContractError
from vcc26.inference.decode import chunk_seed
from vcc26.io.csr_writer import as_count_csr
from vcc26.seed import rng

MAX_CHUNK_CELLS = 64
MAX_TARGET_CELLS = 400
# 64 cells by the 18,533 official genes is 1,186,112 values. The cap sits just
# above that and well below a 360,000-cell block.
MAX_CHUNK_VALUES = 64 * 20_000
TV_IMPLAUSIBLE = 0.25
MASS_RATIO_MIN = 0.5
MASS_RATIO_MAX = 2.0
EXTREME_LOG2FC = 1.0
EXTREME_FRACTION = 0.02
ZERO_RATE_MAE_BLOCK = 0.20
_DEPTH_QUANTILES = (0.1, 0.25, 0.5, 0.75, 0.9)


def assert_chunk_bounds(n_cells: int, n_genes: int) -> None:
    """Refuse a dense workspace that is not one bounded chunk."""

    if isinstance(n_cells, bool) or not isinstance(n_cells, int) or n_cells < 1:
        raise ContractError("n_cells must be a positive int")
    if isinstance(n_genes, bool) or not isinstance(n_genes, int) or n_genes < 1:
        raise ContractError("n_genes must be a positive int")
    if n_cells > MAX_CHUNK_CELLS or n_cells * n_genes > MAX_CHUNK_VALUES:
        raise ContractError(
            "decoder chunk would densify more than one bounded cell block; "
            "the full prediction matrix is not allocated"
        )


def align_logfc(
    official_genes: tuple[str, ...] | list[str],
    w1_genes: tuple[str, ...] | list[str],
    logfc_w1: np.ndarray,
) -> dict[str, Any]:
    """Place Stage-A log2 fold-changes on the official axis.

    Official genes absent from the Stage-A axis are NaN. They are not set to
    zero. Stage-A genes absent from the official axis are counted and dropped;
    the submission axis is the official list, in that order.
    """

    genes = tuple(official_genes)
    source_genes = tuple(w1_genes)
    if len(set(genes)) != len(genes):
        raise ContractError("official gene axis has a duplicate symbol")
    if len(set(source_genes)) != len(source_genes):
        raise ContractError("Stage-A gene axis has a duplicate symbol")
    source = np.asarray(logfc_w1, dtype=np.float64)
    if source.shape != (len(source_genes),):
        raise ContractError("Stage-A logFC does not match its gene axis")
    if not np.isfinite(source).all():
        raise ContractError("Stage-A logFC has a non-finite value")
    index = {gene: position for position, gene in enumerate(source_genes)}
    aligned = np.full(len(genes), np.nan, dtype=np.float64)
    on_axis = np.zeros(len(genes), dtype=bool)
    for position, gene in enumerate(genes):
        source_position = index.get(gene)
        if source_position is None:
            continue
        on_axis[position] = True
        aligned[position] = source[source_position]
    official = set(genes)
    absent = tuple(gene for gene in source_genes if gene not in official)
    return {
        "logfc": aligned,
        "on_axis": on_axis,
        "n_official_genes": len(genes),
        "n_on_axis": int(on_axis.sum()),
        "n_off_axis": int((~on_axis).sum()),
        "n_stage_a_genes_absent_from_official": len(absent),
    }


def rate_plan(
    gene_sum: np.ndarray,
    logfc: np.ndarray,
    on_axis: np.ndarray,
) -> dict[str, Any]:
    """NTC composition, and the same composition after the on-axis center.

    ``logfc`` is NaN off the Stage-A axis. A finite value there would be a
    filled-in zero effect, which this decoder refuses.
    """

    base = np.asarray(gene_sum, dtype=np.float64)
    effects = np.asarray(logfc, dtype=np.float64)
    mask = np.asarray(on_axis, dtype=bool)
    if base.ndim != 1 or effects.shape != base.shape or mask.shape != base.shape:
        raise ContractError("control totals, logFC, and axis mask lengths differ")
    if np.any(base < 0) or not np.isfinite(base).all():
        raise ContractError("control gene totals must be finite and nonnegative")
    total = float(base.sum())
    if total <= 0:
        raise ContractError("control composition has no counts")
    if np.any(mask & ~np.isfinite(effects)):
        raise ContractError("on-axis logFC must be finite")
    if np.any(~mask & np.isfinite(effects)):
        raise ContractError("off-axis genes must stay missing, not zero")
    p_ntc = base / total
    factor = np.ones(base.shape, dtype=np.float64)
    factor[mask] = np.exp2(effects[mask])
    raw = p_ntc * factor
    if np.any(raw < 0) or not np.isfinite(raw).all():
        raise ContractError("perturbed composition is not a finite nonnegative rate")
    mass_ratio = float(raw.sum())
    if mass_ratio <= 0 or not np.isfinite(mass_ratio):
        raise ContractError("perturbed composition has no mass")
    p_w1 = raw / mass_ratio
    supported = mask & (p_ntc > 0)
    n_supported = int(supported.sum())
    n_extreme = int(np.sum(supported & (np.abs(effects) > EXTREME_LOG2FC)))
    extreme_fraction = 0.0 if n_supported == 0 else n_extreme / n_supported
    silent = mask & (base == 0)
    weighted = _weighted_logfc(p_ntc, effects, supported)
    return {
        "p_ntc": p_ntc,
        "p_w1": p_w1,
        "mass_ratio": mass_ratio,
        "log2_renorm_offset": float(np.log2(mass_ratio)),
        "total_variation": _total_variation(p_w1, p_ntc),
        "n_on_axis_supported": n_supported,
        "n_on_axis_silent": int(silent.sum()),
        "n_extreme_supported": n_extreme,
        "extreme_fraction": extreme_fraction,
        "expression_weighted_log2fc": weighted,
        "max_abs_log2fc_on_axis": (
            None if not np.any(mask) else float(np.max(np.abs(effects[mask])))
        ),
    }


def compare_rates(
    plan: dict[str, Any],
    *,
    gene_nnz: np.ndarray | None = None,
    n_cells: int | None = None,
    library_sizes: np.ndarray | None = None,
) -> dict[str, Any]:
    """Compare the W1 composition with the zero-effect NTC composition.

    Thresholds are fixed in this module. They are not fit to a score.
    """

    total_variation = float(plan["total_variation"])
    mass_ratio = float(plan["mass_ratio"])
    extreme_fraction = float(plan["extreme_fraction"])
    reasons: list[str] = []
    if total_variation > TV_IMPLAUSIBLE:
        reasons.append(
            f"total variation {total_variation:.6f} exceeds {TV_IMPLAUSIBLE}"
        )
    if not MASS_RATIO_MIN <= mass_ratio <= MASS_RATIO_MAX:
        reasons.append(
            f"composition mass ratio {mass_ratio:.6f} is outside "
            f"[{MASS_RATIO_MIN}, {MASS_RATIO_MAX}]"
        )
    if extreme_fraction > EXTREME_FRACTION:
        reasons.append(
            f"fraction of supported on-axis genes with |log2FC| > {EXTREME_LOG2FC} "
            f"is {extreme_fraction:.6f}, above {EXTREME_FRACTION}"
        )
    technical: dict[str, Any] | None = None
    if gene_nnz is not None and n_cells is not None and library_sizes is not None:
        technical = zero_rate_gap(
            plan["p_ntc"],
            gene_nnz,
            n_cells=n_cells,
            library_sizes=library_sizes,
        )
    return {
        "comparator": "zero_effect_ntc_composition",
        "generator": "multinomial_empirical_library_size",
        "copies_ntc_rows": False,
        "total_variation": total_variation,
        "mass_ratio": mass_ratio,
        "log2_renorm_offset": float(plan["log2_renorm_offset"]),
        "extreme_fraction": extreme_fraction,
        "expression_weighted_log2fc": plan["expression_weighted_log2fc"],
        "max_abs_log2fc_on_axis": plan["max_abs_log2fc_on_axis"],
        "n_on_axis_supported": plan["n_on_axis_supported"],
        "n_on_axis_silent": plan["n_on_axis_silent"],
        "center_shift_implausible": bool(reasons),
        "reasons": reasons,
        "thresholds": {
            "total_variation": TV_IMPLAUSIBLE,
            "mass_ratio": [MASS_RATIO_MIN, MASS_RATIO_MAX],
            "extreme_abs_log2fc": EXTREME_LOG2FC,
            "extreme_fraction": EXTREME_FRACTION,
            "zero_rate_mae": ZERO_RATE_MAE_BLOCK,
        },
        "technical_match": technical,
        "official_score_claimed": False,
    }


def zero_rate_gap(
    p_ntc: np.ndarray,
    gene_nnz: np.ndarray,
    *,
    n_cells: int,
    library_sizes: np.ndarray,
) -> dict[str, Any]:
    """Mean absolute zero-rate error of a multinomial at the median depth.

    This is the zero-effect arm against the measured controls. It does not
    use the W1 center. A large gap means the multinomial under-disperses
    relative to the controls; it is not an official metric.
    """

    if isinstance(n_cells, bool) or not isinstance(n_cells, int) or n_cells < 1:
        raise ContractError("n_cells must be a positive int")
    probabilities = np.asarray(p_ntc, dtype=np.float64)
    detected = np.asarray(gene_nnz, dtype=np.float64)
    depths = np.asarray(library_sizes, dtype=np.int64)
    if probabilities.shape != detected.shape:
        raise ContractError("zero-rate inputs do not share a gene axis")
    positive = depths[depths > 0]
    if positive.size == 0:
        raise ContractError("library sizes have no positive depth")
    observed_zero = 1.0 - detected / float(n_cells)
    median_depth = float(np.median(positive))
    clipped = np.clip(probabilities, 0.0, 1.0 - 1e-15)
    expected_zero = np.exp(median_depth * np.log1p(-clipped))
    mask = (observed_zero > 0.05) & (observed_zero < 0.95) & (probabilities > 0)
    if not np.any(mask):
        mae = 0.0
        n_genes = 0
    else:
        mae = float(np.mean(np.abs(expected_zero[mask] - observed_zero[mask])))
        n_genes = int(mask.sum())
    # A handful of fixture cells cannot support this claim. Official contexts
    # have 18,400 NTC cells.
    exceeds = mae > ZERO_RATE_MAE_BLOCK and n_cells >= 1_000 and n_genes >= 100
    return {
        "zero_rate_mae": mae,
        "n_genes_in_mae": n_genes,
        "median_library_size": median_depth,
        "exceeds_threshold": exceeds,
        "threshold": ZERO_RATE_MAE_BLOCK,
        "arm": "zero_effect",
    }


def sample_target_counts(
    probabilities: np.ndarray,
    library_sizes: np.ndarray,
    n_cells: int,
    seed: int,
) -> sparse.csr_matrix:
    """Fresh nonnegative integer counts for one context-target block.

    ``n_cells`` may be the official 400. Each dense draw is still at most
    ``MAX_CHUNK_CELLS`` rows, then the chunks are stacked as CSR.
    """

    if isinstance(n_cells, bool) or not isinstance(n_cells, int) or n_cells < 1:
        raise ContractError("n_cells must be a positive int")
    if n_cells > MAX_TARGET_CELLS:
        raise ContractError("one target block cannot hold the full prediction matrix")
    prepared = _prepare_probabilities(probabilities)
    depths = _prepare_depths(library_sizes)
    draw = rng(seed)
    blocks: list[sparse.csr_matrix] = []
    remaining = n_cells
    while remaining:
        take = min(MAX_CHUNK_CELLS, remaining)
        assert_chunk_bounds(take, int(prepared.size))
        chosen = draw.choice(depths, size=take, replace=True)
        dense = np.empty((take, prepared.size), dtype=np.int32)
        for index, depth in enumerate(chosen.tolist()):
            dense[index] = draw.multinomial(int(depth), prepared)
        block = sparse.csr_matrix(dense)
        block.eliminate_zeros()
        block.sort_indices()
        blocks.append(block)
        remaining -= take
        del dense
    stacked = blocks[0] if len(blocks) == 1 else sparse.vstack(blocks, format="csr")
    return as_count_csr(stacked)


def realized_summary(
    probabilities: np.ndarray,
    library_sizes: np.ndarray,
    n_cells: int,
    seed: int,
) -> dict[str, Any]:
    """Depth and sparsity of one fresh draw. The count matrix is not returned."""

    counts = sample_target_counts(probabilities, library_sizes, n_cells, seed)
    depths = np.asarray(counts.sum(axis=1)).ravel()
    detected = np.diff(counts.indptr)
    pool = _prepare_depths(library_sizes)
    mean = np.asarray(counts.mean(axis=0)).ravel()
    return {
        "n_cells": int(counts.shape[0]),
        "n_genes": int(counts.shape[1]),
        "nnz": int(counts.nnz),
        "stored_explicit_zeros": int(np.sum(counts.data == 0)) if counts.data.size else 0,
        "min_count": int(counts.data.min()) if counts.data.size else 0,
        "dtype": str(counts.dtype),
        "depths_subset_of_controls": bool(np.isin(depths, pool).all()),
        "library_size_quantiles": _quantiles(depths),
        "detected_gene_quantiles": _quantiles(detected.astype(np.float64, copy=False)),
        "fraction_zero": 1.0 - (counts.nnz / float(counts.shape[0] * counts.shape[1])),
        "composition_correlation": _correlation(mean, probabilities),
    }


def profiles_are_identical(matrix: np.ndarray) -> bool:
    """True when every target row is the same Stage-A vector."""

    rows = np.asarray(matrix, dtype=np.float64)
    if rows.ndim != 2 or rows.shape[0] == 0:
        raise ContractError("Stage-A prediction matrix is empty")
    return bool(np.max(np.abs(rows - rows[0])) == 0.0)


def center_summary(logfc_w1: np.ndarray, alignment: dict[str, Any]) -> dict[str, Any]:
    """Summarize the frozen center. This is not a count distribution."""

    values = np.asarray(logfc_w1, dtype=np.float64)
    return {
        "n_stage_a_genes": int(values.size),
        "n_official_genes": alignment["n_official_genes"],
        "n_on_official_axis": alignment["n_on_axis"],
        "n_off_official_axis": alignment["n_off_axis"],
        "n_stage_a_genes_absent_from_official": alignment[
            "n_stage_a_genes_absent_from_official"
        ],
        "log2fc_min": float(np.min(values)),
        "log2fc_max": float(np.max(values)),
        "log2fc_mean": float(np.mean(values)),
        "log2fc_median": float(np.median(values)),
        "n_abs_log2fc_gt_0_5": int(np.sum(np.abs(values) > 0.5)),
        "n_abs_log2fc_gt_1": int(np.sum(np.abs(values) > 1.0)),
        "finite": bool(np.isfinite(values).all()),
    }


def task_seed(seed: int, index: int) -> int:
    return chunk_seed(seed, index)


def _prepare_probabilities(probabilities: np.ndarray) -> np.ndarray:
    prepared = np.asarray(probabilities, dtype=np.float64)
    if prepared.ndim != 1 or prepared.size == 0:
        raise ContractError("count probabilities must be a non-empty gene vector")
    if np.any(prepared < 0) or not np.isfinite(prepared).all():
        raise ContractError("count probabilities must be finite and nonnegative")
    total = float(prepared.sum())
    if total <= 0:
        raise ContractError("count probabilities have no mass")
    prepared = prepared / total
    drift = 1.0 - float(prepared.sum())
    if abs(drift) > 1e-8:
        raise ContractError("count probabilities do not sum to one")
    prepared[int(np.argmax(prepared))] += drift
    return prepared


def _prepare_depths(library_sizes: np.ndarray) -> np.ndarray:
    depths = np.asarray(library_sizes)
    if depths.ndim != 1 or depths.size == 0:
        raise ContractError("library sizes must be a non-empty vector")
    if not np.issubdtype(depths.dtype, np.integer):
        if np.any(depths != np.floor(depths)):
            raise ContractError("library sizes must be integers")
        depths = depths.astype(np.int64)
    else:
        depths = depths.astype(np.int64, copy=False)
    positive = depths[depths > 0]
    if positive.size == 0:
        raise ContractError("library sizes must contain a positive depth")
    if np.any(depths < 0):
        raise ContractError("library sizes must be nonnegative")
    return positive


def _total_variation(left: np.ndarray, right: np.ndarray) -> float:
    return float(0.5 * np.abs(left - right).sum())


def _weighted_logfc(
    p_ntc: np.ndarray,
    logfc: np.ndarray,
    supported: np.ndarray,
) -> float | None:
    if not np.any(supported):
        return None
    weights = p_ntc[supported]
    weight_sum = float(weights.sum())
    if weight_sum <= 0:
        return None
    return float(np.sum(weights * logfc[supported]) / weight_sum)


def _quantiles(values: np.ndarray) -> dict[str, float]:
    computed = np.quantile(np.asarray(values, dtype=np.float64), _DEPTH_QUANTILES)
    return {
        f"q{quantile:g}": float(value)
        for quantile, value in zip(_DEPTH_QUANTILES, computed, strict=True)
    }


def _correlation(left: np.ndarray, right: np.ndarray) -> float | None:
    if left.size != right.size or left.size < 2:
        return None
    if float(np.std(left)) == 0.0 or float(np.std(right)) == 0.0:
        return None
    return float(np.corrcoef(left, right)[0, 1])
