"""Inference stage for the tiny fixture.

Inputs are a coefficient document and a control summary. Perturbation labels
are not a parameter.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from vcc26.errors import ContractError
from vcc26.fixture.spec import TINY_CELLS_PER_TARGET, TINY_CONTEXTS, TINY_TARGETS, tiny_tasks
from vcc26.inference.decode import chunk_seed, sample_counts
from vcc26.inference.mock_predict import (
    ACCEPTS_PERTURBATION_LABELS,
    build_response,
    load_coefficients,
    load_control_summary,
    variation,
)
from vcc26.io.csr_writer import combine_shards, total_counts, write_shard
from vcc26.pipeline.boundaries import DataRef, screen_inference_inputs

__all__ = ["ACCEPTS_PERTURBATION_LABELS", "run_inference"]


def run_inference(
    *,
    coefficients_path: Path,
    control_summary_path: Path,
    shard_dir: Path,
    out_h5ad: Path,
    seed: int,
) -> dict[str, Any]:
    screen_inference_inputs(
        (
            DataRef("frozen_model_weights", "alias://fixture-coefficients"),
            DataRef("official_control_features", "alias://fixture-control-summary"),
            DataRef("licensed_target_features", "alias://fixture-target-indicators"),
            DataRef("phase_manifest", "alias://fixture-spec"),
        )
    )
    coefficients = load_coefficients(coefficients_path)
    summary = load_control_summary(control_summary_path)
    if tuple(summary["genes"]) != coefficients.genes:
        raise ContractError("control summary gene axis does not match the coefficients")
    if tuple(summary["contexts"]) != coefficients.contexts:
        raise ContractError("control summary context order does not match the coefficients")
    correlations: list[float] = []
    shard_dir.mkdir(parents=True, exist_ok=True)
    for index, (context, target) in enumerate(tiny_tasks()):
        _request, _prediction, expected = build_response(coefficients, summary, context, target)
        library = np.asarray(summary["library_sizes_by_context"][context], dtype=np.int64)
        counts = sample_counts(
            expected,
            library,
            TINY_CELLS_PER_TARGET,
            chunk_seed(seed, index),
        )
        write_shard(
            shard_dir,
            index=index,
            matrix=counts,
            context=context,
            target_gene=target,
            genes=coefficients.genes,
        )
        realized = np.asarray(counts.mean(axis=0)).ravel()
        correlations.append(_composition_correlation(realized, expected))
    adata = combine_shards(
        shard_dir,
        out_h5ad,
        contexts=TINY_CONTEXTS,
        targets=TINY_TARGETS,
    )
    counts = adata.n_obs
    return {
        "n_obs": int(counts),
        "n_vars": int(adata.n_vars),
        "var_names": tuple(adata.var_names),
        "obs_columns": tuple(adata.obs.columns),
        "context_order": tuple(dict.fromkeys(adata.obs["context"].tolist())),
        "stored_dtype": str(adata.X.dtype),
        "control_relative_mean_correlation_min": min(correlations),
        "correlations": correlations,
        "weights_sha256": coefficients.weights_sha256,
        "variation": variation(coefficients),
        "total_counts": total_counts(adata.X),
        "accepts_perturbation_labels": ACCEPTS_PERTURBATION_LABELS,
    }


def _composition_correlation(realized: np.ndarray, expected: np.ndarray) -> float:
    realized_mass = float(realized.sum())
    expected_mass = float(expected.sum())
    if realized_mass <= 0 or expected_mass <= 0:
        return float("nan")
    left = realized / realized_mass
    right = expected / expected_mass
    if float(np.std(left)) == 0 or float(np.std(right)) == 0:
        return float("nan")
    return float(np.corrcoef(left, right)[0, 1])
