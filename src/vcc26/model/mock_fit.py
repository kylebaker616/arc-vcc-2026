"""Fit the tiny ridge and write coefficients only.

The training bundle's perturbation labels are read here and are not part of
the coefficient document.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from sklearn.linear_model import Ridge

from vcc26.errors import ContractError
from vcc26.model.coefficient_io import (
    BANNED_DOCUMENT_KEYS,
    CANARY,
    FORMAT,
    canonical_coefficients,
)
from vcc26.model.design import design_matrix, feature_names
from vcc26.train_labels.synthetic import SyntheticTrainingBundle

ALPHA = 0.01


@dataclass(frozen=True)
class FittedMock:
    seed: int
    contexts: tuple[str, ...]
    targets: tuple[str, ...]
    genes: tuple[str, ...]
    feature_names: tuple[str, ...]
    intercept: np.ndarray
    coef: np.ndarray
    alpha: float = ALPHA


def fit_mock(bundle: SyntheticTrainingBundle) -> FittedMock:
    pairs = tuple((context, target) for context in bundle.contexts for target in bundle.targets)
    features = design_matrix(pairs, bundle.contexts, bundle.targets)
    observed = np.vstack([bundle.perturbation_labels[pair] for pair in pairs])
    model = Ridge(alpha=ALPHA, fit_intercept=True, random_state=bundle.seed)
    model.fit(features, observed)
    names = feature_names(bundle.contexts, bundle.targets)
    coef = np.asarray(model.coef_, dtype=np.float64)
    if coef.shape == (len(names), len(bundle.genes)):
        coef = coef.T
    if coef.shape != (len(bundle.genes), len(names)):
        raise ContractError(
            f"ridge coefficients have shape {coef.shape}, "
            f"expected {(len(bundle.genes), len(names))}"
        )
    intercept = np.asarray(model.intercept_, dtype=np.float64)
    if intercept.shape != (len(bundle.genes),):
        raise ContractError("ridge intercept does not match the gene axis")
    return FittedMock(
        seed=bundle.seed,
        contexts=bundle.contexts,
        targets=bundle.targets,
        genes=bundle.genes,
        feature_names=names,
        intercept=intercept,
        coef=coef,
    )


def coefficient_document(fitted: FittedMock) -> dict[str, Any]:
    document: dict[str, Any] = {
        "format": FORMAT,
        "seed": fitted.seed,
        "alpha": fitted.alpha,
        "fit_intercept": True,
        "contexts": list(fitted.contexts),
        "targets": list(fitted.targets),
        "genes": list(fitted.genes),
        "feature_names": list(fitted.feature_names),
        "intercept": _floats(fitted.intercept),
        "coef": [_floats(row) for row in fitted.coef],
        "contains_perturbation_labels": False,
    }
    document["weights_sha256"] = hashlib.sha256(canonical_coefficients(document)).hexdigest()
    _reject_label_payload(document)
    return document


def public_control_summary(bundle: SyntheticTrainingBundle) -> dict[str, Any]:
    """Means and library sizes. The cell-by-gene control matrix stays behind."""

    means: dict[str, list[float]] = {}
    library_sizes: dict[str, list[int]] = {}
    for context, counts in bundle.control_counts.items():
        if counts.ndim != 2 or counts.shape[1] != len(bundle.genes):
            raise ContractError("control counts do not match the fixture gene axis")
        means[context] = _floats(counts.mean(axis=0, dtype=np.float64))
        library_sizes[context] = [int(value) for value in counts.sum(axis=1)]
    summary = {
        "format": "vcc26.control_summary.v1",
        "contexts": list(bundle.contexts),
        "genes": list(bundle.genes),
        "mean_by_context": means,
        "library_sizes_by_context": library_sizes,
        "contains_perturbation_labels": False,
        "contains_control_count_matrix": False,
    }
    _reject_label_payload(summary)
    return summary


def label_document(bundle: SyntheticTrainingBundle) -> dict[str, Any]:
    """Training sidecar. Inference is not given this document."""

    pairs = {
        f"{context}\t{target}": _floats(values)
        for (context, target), values in bundle.perturbation_labels.items()
    }
    return {
        "format": "vcc26.training_labels.v1",
        "role": "experimental_perturbation_response",
        "canary": CANARY,
        "seed": bundle.seed,
        "perturbation_labels": pairs,
    }


def _reject_label_payload(document: Mapping[str, Any]) -> None:
    found = sorted(set(document) & BANNED_DOCUMENT_KEYS)
    if found:
        raise ContractError(
            "inference document contains training-label fields: " + ", ".join(found)
        )
    if document.get("contains_perturbation_labels") is not False:
        raise ContractError("inference document must declare contains_perturbation_labels false")
    text = json.dumps(document)
    if CANARY in text:
        raise ContractError("inference document contains the training-label canary")


def _floats(values: Sequence[float] | np.ndarray) -> list[float]:
    return [float(value) for value in np.asarray(values, dtype=np.float64).tolist()]
