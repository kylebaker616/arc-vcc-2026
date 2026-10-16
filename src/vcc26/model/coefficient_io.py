"""Coefficient document shape shared by fitting and inference.

This module has no training labels and no model fit.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from typing import Any

FORMAT = "vcc26.mock_ridge.v1"
CANARY = "train-label-canary"
COEFFICIENT_FIELDS = (
    "format",
    "seed",
    "alpha",
    "fit_intercept",
    "contexts",
    "targets",
    "genes",
    "feature_names",
    "intercept",
    "coef",
    "contains_perturbation_labels",
)
BANNED_DOCUMENT_KEYS = frozenset(
    {
        "perturbation_labels",
        "experimental_perturbation_response",
        "training_labels",
        "lfc_labels",
        "canary",
    }
)


def canonical_coefficients(document: Mapping[str, Any]) -> bytes:
    payload = {key: document[key] for key in COEFFICIENT_FIELDS}
    return json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
