"""Tiny fixture dimensions. Context order is the spec order, not alphabetical."""

from __future__ import annotations

TINY_NAME = "tiny"
TINY_CONTEXTS = ("CTX_B", "CTX_A")
TINY_TARGETS = ("TGT_B", "TGT_A")
TINY_N_GENES = 40
TINY_CONTROLS_PER_CONTEXT = 10
TINY_CELLS_PER_TARGET = 10
TINY_SEED = 0
TINY_ORIGIN = "tiny-engineering-fixture"
TINY_FOLD = "fixture-tiny"


def tiny_genes() -> tuple[str, ...]:
    """Forty symbols with the first two deliberately out of alphabetical order."""

    genes = [f"G{index:02d}" for index in range(TINY_N_GENES)]
    genes[0], genes[1] = genes[1], genes[0]
    return tuple(genes)


def tiny_tasks() -> tuple[tuple[str, str], ...]:
    return tuple((context, target) for context in TINY_CONTEXTS for target in TINY_TARGETS)


def predicted_cells() -> int:
    return len(TINY_CONTEXTS) * len(TINY_TARGETS) * TINY_CELLS_PER_TARGET
