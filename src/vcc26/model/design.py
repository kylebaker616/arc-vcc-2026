"""Drop-first context and target indicators.

Column order follows the stored context tuple and target tuple. Those tuples
are the fixture manifest. Sorting them alphabetically is not part of the design.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from vcc26.errors import ContractError


def feature_names(contexts: Sequence[str], targets: Sequence[str]) -> tuple[str, ...]:
    _check_levels(contexts, targets)
    context_columns = tuple(f"context:{name}" for name in contexts[1:])
    target_columns = tuple(f"target:{name}" for name in targets[1:])
    return context_columns + target_columns


def design_row(
    context: str,
    target: str,
    contexts: Sequence[str],
    targets: Sequence[str],
) -> np.ndarray:
    names = feature_names(contexts, targets)
    if context not in tuple(contexts):
        raise ContractError(f"context {context} is not in the fixture manifest")
    if target not in tuple(targets):
        raise ContractError(f"target {target} is not in the fixture manifest")
    row = np.zeros(len(names), dtype=np.float64)
    context_index = tuple(contexts).index(context)
    target_index = tuple(targets).index(target)
    if context_index > 0:
        row[context_index - 1] = 1.0
    target_offset = len(contexts) - 1
    if target_index > 0:
        row[target_offset + target_index - 1] = 1.0
    return row


def design_matrix(
    pairs: Sequence[tuple[str, str]],
    contexts: Sequence[str],
    targets: Sequence[str],
) -> np.ndarray:
    if len(pairs) == 0:
        raise ContractError("design matrix needs at least one context-target pair")
    return np.vstack([design_row(context, target, contexts, targets) for context, target in pairs])


def _check_levels(contexts: Sequence[str], targets: Sequence[str]) -> None:
    if isinstance(contexts, (str, bytes)) or len(tuple(contexts)) < 2:
        raise ContractError("design needs at least two contexts")
    if isinstance(targets, (str, bytes)) or len(tuple(targets)) < 2:
        raise ContractError("design needs at least two targets")
    if len(set(contexts)) != len(tuple(contexts)) or len(set(targets)) != len(tuple(targets)):
        raise ContractError("design levels must be unique")
