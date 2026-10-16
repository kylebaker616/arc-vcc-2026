from __future__ import annotations

import numpy as np
import pytest

from vcc26.compliance.permissions import CONSERVATIVE_DEFAULTS
from vcc26.contracts import PredictionRequest, ResponsePrediction, TrainingArtifactManifest
from vcc26.errors import ContractError, LeakageError
from vcc26.io.challenge_contract import N_GENES

_HASH = "ab" * 32


def _request(**overrides: object) -> PredictionRequest:
    payload: dict[str, object] = {
        "context_id": "C",
        "target_gene": "ABCD1",
        "control_features": np.array([1.0, 2.0]),
        "target_features": np.array([0.2]),
        "input_data_origin": "vcc2026-validation-controls",
        "fold_ids": ("context-holdout-dev",),
        "allowed_contexts": ("C", "A", "B"),
    }
    payload.update(overrides)
    return PredictionRequest(**payload)  # type: ignore[arg-type]


def _prediction(**overrides: object) -> ResponsePrediction:
    genes = tuple(f"G{i:05d}" for i in range(N_GENES))
    zeros = np.zeros(N_GENES, dtype=np.float64)
    payload: dict[str, object] = {
        "genes": genes,
        "mean_cpm": zeros,
        "lfc": zeros.copy(),
        "p_de": zeros.copy(),
        "sign_confidence": np.ones(N_GENES, dtype=np.float64),
        "dispersion": zeros.copy(),
        "detection_rate": zeros.copy(),
        "input_data_origin": "public-crispri-train",
        "fold_ids": ("context-holdout-dev",),
        "provenance": {"checkpoint": "untrained"},
    }
    payload.update(overrides)
    return ResponsePrediction(**payload)  # type: ignore[arg-type]


def _manifest(**overrides: object) -> TrainingArtifactManifest:
    payload: dict[str, object] = {
        "artifact_id": "w0-untrained",
        "seed": 0,
        "input_data_origin": "public-crispri-train",
        "fold_ids": ("context-holdout-dev",),
        "training_inputs": ("experimental_perturbation_response",),
        "inference_inputs": ("frozen_model_weights",),
        "weights_sha256": _HASH,
        "permissions": dict(CONSERVATIVE_DEFAULTS),
    }
    payload.update(overrides)
    return TrainingArtifactManifest(**payload)  # type: ignore[arg-type]


def test_prediction_request_records_origin_and_folds() -> None:
    request = _request()
    assert request.input_data_origin == "vcc2026-validation-controls"
    assert request.fold_ids == ("context-holdout-dev",)
    assert request.context_id == "C"
    assert request.allowed_contexts == ("C", "A", "B")


def test_prediction_request_rejects_controls_paths_and_nonfinite_features() -> None:
    with pytest.raises(ContractError):
        _request(target_gene="non-targeting")
    with pytest.raises(ContractError):
        _request(input_data_origin="/tmp/experimental_response.h5ad")
    with pytest.raises(ContractError):
        _request(control_features=np.array([1.0, np.nan]))
    with pytest.raises(ContractError):
        _request(context_id="Z")


def test_response_prediction_official_axis_and_nonnegative_means() -> None:
    prediction = _prediction()
    assert len(prediction.genes) == N_GENES
    assert prediction.provenance["process"] == "inference"
    assert prediction.provenance["input_data_origin"] == "public-crispri-train"
    assert prediction.provenance["fold_ids"] == ("context-holdout-dev",)
    with pytest.raises(ContractError):
        _prediction(genes=tuple(f"G{i:05d}" for i in range(N_GENES - 1)))
    with pytest.raises(ContractError):
        _prediction(mean_cpm=np.full(N_GENES, -1.0))


def test_response_prediction_rejects_forbidden_provenance() -> None:
    with pytest.raises(ContractError):
        _prediction(provenance={"experimental_response_path": "measured.h5ad"})
    with pytest.raises(ContractError):
        _prediction(provenance={"process": "train"})
    with pytest.raises(ContractError):
        _prediction(p_de=np.full(N_GENES, 1.5))


def test_training_artifact_separates_response_files_from_inference() -> None:
    manifest = _manifest()
    assert "experimental_perturbation_response" in manifest.training_inputs
    assert "experimental_perturbation_response" not in manifest.inference_inputs
    with pytest.raises(LeakageError):
        _manifest(inference_inputs=("experimental_perturbation_response",))


def test_training_artifact_rejects_a_short_weight_hash() -> None:
    with pytest.raises(ContractError):
        _manifest(weights_sha256="abc")
