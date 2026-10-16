"""Seeded draws for later training and decoding. C00 only checks repeatability."""

from __future__ import annotations

import numpy as np

from vcc26.errors import ContractError


def rng(seed: int) -> np.random.Generator:
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ContractError("seed must be a nonnegative int")
    return np.random.default_rng(np.random.SeedSequence(seed))


def deterministic_draws(seed: int, n: int = 8) -> np.ndarray:
    if isinstance(n, bool) or not isinstance(n, int) or n <= 0:
        raise ContractError("n must be a positive int")
    return rng(seed).random(n)
