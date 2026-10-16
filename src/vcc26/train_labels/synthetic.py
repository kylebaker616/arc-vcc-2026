"""Synthetic controls and perturbation labels for the tiny fixture.

The label array is training data. Serialization for inference keeps control
means and library sizes, not this array.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from vcc26.errors import ContractError
from vcc26.fixture.spec import (
    TINY_CONTEXTS,
    TINY_CONTROLS_PER_CONTEXT,
    TINY_N_GENES,
    TINY_TARGETS,
    tiny_genes,
    tiny_tasks,
)
from vcc26.model.coefficient_io import CANARY
from vcc26.seed import rng

ACCEPTS_PERTURBATION_LABELS = True


@dataclass(frozen=True)
class SyntheticTrainingBundle:
    contexts: tuple[str, ...]
    targets: tuple[str, ...]
    genes: tuple[str, ...]
    control_counts: dict[str, np.ndarray]
    perturbation_labels: dict[tuple[str, str], np.ndarray]
    seed: int
    canary: str = CANARY


def build_synthetic_training(seed: int) -> SyntheticTrainingBundle:
    """Fit-ready controls and log-fold labels. Both axes carry signal."""

    contexts = TINY_CONTEXTS
    targets = TINY_TARGETS
    genes = tiny_genes()
    if len(genes) != TINY_N_GENES:
        raise ContractError("tiny gene axis has the wrong length")
    controls = {
        context: _control_counts(seed, index, len(genes))
        for index, context in enumerate(contexts)
    }
    labels = {
        (context, target): _label_lfc(seed, context_index, target_index, len(genes))
        for context_index, context in enumerate(contexts)
        for target_index, target in enumerate(targets)
    }
    missing = [pair for pair in tiny_tasks() if pair not in labels]
    if missing:
        raise ContractError("synthetic labels are missing a fixture task")
    return SyntheticTrainingBundle(
        contexts=contexts,
        targets=targets,
        genes=genes,
        control_counts=controls,
        perturbation_labels=labels,
        seed=seed,
    )


def _control_counts(seed: int, context_index: int, n_genes: int) -> np.ndarray:
    draw = rng(_mix(seed, 100 + context_index))
    weights = np.full(n_genes, 0.15, dtype=np.float64)
    half = n_genes // 2
    if context_index == 0:
        weights[:half] = 4.0
    else:
        weights[half:] = 4.0
    weights /= weights.sum()
    depths = draw.integers(400, 900, size=TINY_CONTROLS_PER_CONTEXT)
    rows = np.vstack([draw.multinomial(int(depth), weights) for depth in depths])
    return rows.astype(np.int32, copy=False)


def _label_lfc(seed: int, context_index: int, target_index: int, n_genes: int) -> np.ndarray:
    """Additive context and target effects, plus a seeded wiggle."""

    effect = np.zeros(n_genes, dtype=np.float64)
    block = n_genes // 5
    if target_index == 0:
        effect[0:block] = 1.15
        effect[block : 2 * block] = -0.75
    else:
        effect[2 * block : 3 * block] = 1.05
        effect[3 * block : 4 * block] = -0.65
    if context_index == 0:
        effect[: n_genes // 2] += 0.40
    else:
        effect[n_genes // 2 :] += 0.55
    noise_seed = _mix(seed, 200 + 10 * context_index + target_index)
    wiggle = rng(noise_seed).normal(0.0, 0.01, size=n_genes)
    return effect + wiggle


def _mix(seed: int, index: int) -> int:
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ContractError("seed must be a nonnegative int")
    if isinstance(index, bool) or not isinstance(index, int) or index < 0:
        raise ContractError("index must be a nonnegative int")
    return seed + index * 1_000_003
