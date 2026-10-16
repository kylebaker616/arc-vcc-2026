"""Predict fixture responses from serialized coefficients.

This module does not import the training-label package or the fitting module.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from vcc26.contracts import PredictionRequest, ResponsePrediction
from vcc26.errors import ContractError, LeakageError
from vcc26.fixture.spec import TINY_FOLD, TINY_ORIGIN
from vcc26.model.coefficient_io import (
    BANNED_DOCUMENT_KEYS,
    COEFFICIENT_FIELDS,
    FORMAT,
    canonical_coefficients,
)
from vcc26.model.design import design_row

ACCEPTS_PERTURBATION_LABELS = False


@dataclass(frozen=True)
class LoadedCoefficients:
    seed: int
    contexts: tuple[str, ...]
    targets: tuple[str, ...]
    genes: tuple[str, ...]
    feature_names: tuple[str, ...]
    intercept: np.ndarray
    coef: np.ndarray
    alpha: float
    weights_sha256: str


def load_coefficients(path: Path) -> LoadedCoefficients:
    document = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ContractError("coefficient file must contain a mapping")
    _reject_labels(document)
    if document.get("format") != FORMAT:
        raise ContractError("coefficient format is not the mock ridge document")
    missing = [key for key in (*COEFFICIENT_FIELDS, "weights_sha256") if key not in document]
    if missing:
        raise ContractError("coefficient file is missing " + ", ".join(missing))
    digest = hashlib.sha256(canonical_coefficients(document)).hexdigest()
    if digest != document["weights_sha256"]:
        raise ContractError("coefficient hash does not match the document")
    contexts = tuple(document["contexts"])
    targets = tuple(document["targets"])
    genes = tuple(document["genes"])
    names = tuple(document["feature_names"])
    intercept = np.asarray(document["intercept"], dtype=np.float64)
    coef = np.asarray(document["coef"], dtype=np.float64)
    if coef.shape != (len(genes), len(names)) or intercept.shape != (len(genes),):
        raise ContractError("coefficient arrays do not match the stored gene axis")
    return LoadedCoefficients(
        seed=int(document["seed"]),
        contexts=contexts,
        targets=targets,
        genes=genes,
        feature_names=names,
        intercept=intercept,
        coef=coef,
        alpha=float(document["alpha"]),
        weights_sha256=digest,
    )


def load_control_summary(path: Path) -> dict[str, Any]:
    document = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ContractError("control summary must contain a mapping")
    _reject_labels(document)
    if document.get("contains_control_count_matrix") is not False:
        raise ContractError("control summary must not carry the control count matrix")
    required = ("contexts", "genes", "mean_by_context", "library_sizes_by_context")
    missing = [key for key in required if key not in document]
    if missing:
        raise ContractError("control summary is missing " + ", ".join(missing))
    return document


def predict_lfc(coefficients: LoadedCoefficients, context: str, target: str) -> np.ndarray:
    row = design_row(context, target, coefficients.contexts, coefficients.targets)
    if row.shape != (coefficients.coef.shape[1],):
        raise ContractError("design row does not match the coefficient columns")
    predicted = coefficients.intercept + coefficients.coef @ row
    if predicted.shape != (len(coefficients.genes),) or not np.isfinite(predicted).all():
        raise ContractError("predicted log-fold change is not a finite gene vector")
    return predicted


def control_relative_mean(control_mean: np.ndarray, lfc: np.ndarray) -> np.ndarray:
    """Expected counts relative to the context control mean.

    ``mean = control_mean * exp(clipped log-fold change)``. A zero log-fold
    change leaves the control mean unchanged.
    """

    baseline = np.asarray(control_mean, dtype=np.float64)
    change = np.asarray(lfc, dtype=np.float64)
    if baseline.shape != change.shape or baseline.ndim != 1:
        raise ContractError("control mean and log-fold change must share one gene axis")
    if not np.isfinite(baseline).all() or np.any(baseline < 0):
        raise ContractError("control mean must be finite and nonnegative")
    if not np.isfinite(change).all():
        raise ContractError("log-fold change must be finite")
    expected = baseline * np.exp(np.clip(change, -4.0, 4.0))
    if not np.isfinite(expected).all() or np.any(expected < 0):
        raise ContractError("control-relative mean is not finite and nonnegative")
    if float(expected.sum()) <= 0:
        raise ContractError("control-relative mean has no mass")
    return expected


def variation(coefficients: LoadedCoefficients) -> dict[str, float | bool]:
    context_a, context_b = coefficients.contexts[0], coefficients.contexts[1]
    target_a, target_b = coefficients.targets[0], coefficients.targets[1]
    base = predict_lfc(coefficients, context_a, target_a)
    by_target = predict_lfc(coefficients, context_a, target_b)
    by_context = predict_lfc(coefficients, context_b, target_a)
    target_delta = float(np.max(np.abs(base - by_target)))
    context_delta = float(np.max(np.abs(base - by_context)))
    return {
        "varies_by_target": target_delta > 1e-6,
        "varies_by_context": context_delta > 1e-6,
        "max_abs_target_delta": target_delta,
        "max_abs_context_delta": context_delta,
    }


def build_response(
    coefficients: LoadedCoefficients,
    summary: Mapping[str, Any],
    context: str,
    target: str,
) -> tuple[PredictionRequest, ResponsePrediction, np.ndarray]:
    genes = coefficients.genes
    control_mean = np.asarray(summary["mean_by_context"][context], dtype=np.float64)
    lfc = predict_lfc(coefficients, context, target)
    expected = control_relative_mean(control_mean, lfc)
    request = PredictionRequest(
        context_id=context,
        target_gene=target,
        control_features=control_mean,
        target_features=np.array([float(coefficients.targets.index(target))], dtype=np.float64),
        input_data_origin=TINY_ORIGIN,
        fold_ids=(TINY_FOLD,),
        phase="validation",
        allowed_contexts=coefficients.contexts,
    )
    detection = np.clip(1.0 - np.exp(-np.clip(expected, 0.0, 20.0)), 0.0, 1.0)
    zeros = np.zeros(len(genes), dtype=np.float64)
    prediction = ResponsePrediction(
        genes=genes,
        mean_cpm=expected,
        lfc=lfc,
        p_de=zeros,
        sign_confidence=zeros,
        dispersion=np.ones(len(genes), dtype=np.float64),
        detection_rate=detection,
        input_data_origin=TINY_ORIGIN,
        fold_ids=(TINY_FOLD,),
        provenance={
            "checkpoint": "mock-ridge",
            "weights_sha256": coefficients.weights_sha256,
            "mean_cpm_scale": "fixture_expected_counts_not_official_cpm",
            "de_calls": "not_computed",
        },
        official_axis=False,
    )
    return request, prediction, expected


def _reject_labels(document: Mapping[str, Any]) -> None:
    found = sorted(set(document) & BANNED_DOCUMENT_KEYS)
    if found or document.get("contains_perturbation_labels") is True:
        raise LeakageError(
            "inference refused a document that carries perturbation labels",
            violations=tuple(found) or ("contains_perturbation_labels",),
        )
