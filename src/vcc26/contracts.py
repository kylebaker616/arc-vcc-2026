"""Type-checked train and inference contracts.

Training artifacts may name experimental perturbation-response inputs.
Response predictions and their provenance may not.
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from vcc26.compliance.permissions import check_permissions
from vcc26.errors import ContractError
from vcc26.io.challenge_contract import CONTROL_ROW_LABELS, N_GENES, assert_gene_axis
from vcc26.pipeline.boundaries import DataRef, assert_inference_inputs

_SHA256 = re.compile(r"^[0-9a-fA-F]{64}$")
_FORBIDDEN_PROVENANCE = frozenset(
    {
        "experimental_perturbation_response",
        "experimental_response_path",
        "published_response_vector",
        "held_out_reference_response",
        "reference_response",
    }
)


def _origin(value: object) -> str:
    if not isinstance(value, str):
        raise ContractError("input_data_origin must be a dataset identifier string")
    origin = value.strip()
    if not origin or origin.startswith(("/", "~")) or "\\" in origin or "://" in origin:
        raise ContractError("input_data_origin must be a dataset identifier, not a filesystem path")
    return origin


def _ids(value: object, name: str) -> tuple[str, ...]:
    if isinstance(value, (str, bytes)) or not isinstance(value, Sequence) or len(value) == 0:
        raise ContractError(f"{name} must be a non-empty sequence of strings")
    items = tuple(value)
    if any(not isinstance(item, str) or not item.strip() for item in items):
        raise ContractError(f"{name} entries must be non-empty strings")
    if len(set(items)) != len(items):
        raise ContractError(f"duplicate entries in {name}")
    return items


def _vector(value: object, name: str) -> np.ndarray:
    array = np.asarray(value)
    if array.ndim != 1 or array.size == 0 or not np.issubdtype(array.dtype, np.number):
        raise ContractError(f"{name} must be a non-empty numeric 1-d array")
    out = np.array(array, dtype=np.float64, copy=True)
    if not np.isfinite(out).all():
        raise ContractError(f"{name} must be finite")
    return out


def _aligned(
    value: object,
    name: str,
    length: int,
    *,
    nonnegative: bool = False,
    unit_interval: bool = False,
) -> np.ndarray:
    array = np.asarray(value)
    if array.shape != (length,) or not np.issubdtype(array.dtype, np.number):
        raise ContractError(f"{name} must be a numeric vector of length {length}")
    out = np.array(array, dtype=np.float64, copy=True)
    if not np.isfinite(out).all():
        raise ContractError(f"{name} must be finite")
    if nonnegative and np.any(out < 0):
        raise ContractError(f"{name} must be nonnegative")
    if unit_interval and (np.any(out < 0) or np.any(out > 1)):
        raise ContractError(f"{name} must lie in [0, 1]")
    return out


@dataclass(frozen=True, eq=False)
class PredictionRequest:
    """Inference input: controls, target features, origin, and fold ids.

    Experimental perturbation-response values are not a field on this request.
    """

    context_id: str
    target_gene: str
    control_features: np.ndarray
    target_features: np.ndarray
    input_data_origin: str
    fold_ids: tuple[str, ...]
    phase: str = "validation"
    allowed_contexts: tuple[str, ...] | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.context_id, str) or not self.context_id.strip():
            raise ContractError("context_id must be a non-empty string from the phase manifest")
        if not isinstance(self.target_gene, str) or not self.target_gene.strip():
            raise ContractError("target_gene must be a non-empty string")
        if self.target_gene.casefold() in CONTROL_ROW_LABELS:
            raise ContractError("target_gene must not be a control label")
        if self.phase not in {"validation", "final"}:
            raise ContractError("phase must be validation or final")
        if self.allowed_contexts is not None and self.context_id not in tuple(
            self.allowed_contexts
        ):
            raise ContractError("context_id is not in the phase manifest")
        object.__setattr__(self, "input_data_origin", _origin(self.input_data_origin))
        object.__setattr__(self, "fold_ids", _ids(self.fold_ids, "fold_ids"))
        object.__setattr__(
            self,
            "control_features",
            _vector(self.control_features, "control_features"),
        )
        object.__setattr__(
            self,
            "target_features",
            _vector(self.target_features, "target_features"),
        )


@dataclass(frozen=True, eq=False)
class ResponsePrediction:
    """Coherent response statistics on a gene axis.

    The default axis is the official 18,533-gene list. ``official_axis=False``
    is an engineering fixture and cannot be marked as a submission.
    """

    genes: tuple[str, ...]
    mean_cpm: np.ndarray
    lfc: np.ndarray
    p_de: np.ndarray
    sign_confidence: np.ndarray
    dispersion: np.ndarray
    detection_rate: np.ndarray
    input_data_origin: str
    fold_ids: tuple[str, ...]
    provenance: Mapping[str, Any]
    official_axis: bool = True

    def __post_init__(self) -> None:
        if not isinstance(self.official_axis, bool):
            raise ContractError("official_axis must be a bool")
        genes_in = tuple(self.genes)
        if not self.official_axis and len(genes_in) == 0:
            raise ContractError("fixture gene axis must be non-empty")
        expected = N_GENES if self.official_axis else len(genes_in)
        assert_gene_axis(genes_in, expected_length=expected)
        genes = genes_in
        origin = _origin(self.input_data_origin)
        folds = _ids(self.fold_ids, "fold_ids")
        if not isinstance(self.provenance, Mapping):
            raise ContractError("provenance must be a mapping")
        if set(self.provenance) & _FORBIDDEN_PROVENANCE:
            raise ContractError("provenance names an experimental perturbation-response input")
        if "process" in self.provenance and self.provenance["process"] != "inference":
            raise ContractError("ResponsePrediction provenance process must be inference")
        if not self.official_axis and self.provenance.get("official_submission") is True:
            raise ContractError("fixture predictions cannot be marked as an official submission")
        length = len(genes)
        object.__setattr__(self, "genes", genes)
        object.__setattr__(self, "input_data_origin", origin)
        object.__setattr__(self, "fold_ids", folds)
        object.__setattr__(
            self, "mean_cpm", _aligned(self.mean_cpm, "mean_cpm", length, nonnegative=True)
        )
        object.__setattr__(self, "lfc", _aligned(self.lfc, "lfc", length))
        object.__setattr__(
            self, "p_de", _aligned(self.p_de, "p_de", length, unit_interval=True)
        )
        object.__setattr__(
            self,
            "sign_confidence",
            _aligned(self.sign_confidence, "sign_confidence", length, unit_interval=True),
        )
        object.__setattr__(
            self,
            "dispersion",
            _aligned(self.dispersion, "dispersion", length, nonnegative=True),
        )
        object.__setattr__(
            self,
            "detection_rate",
            _aligned(self.detection_rate, "detection_rate", length, unit_interval=True),
        )
        provenance = dict(self.provenance)
        provenance["input_data_origin"] = origin
        provenance["fold_ids"] = folds
        provenance["process"] = "inference"
        if not self.official_axis:
            provenance["engineering_fixture"] = True
            provenance["official_submission"] = False
        object.__setattr__(self, "provenance", provenance)


@dataclass(frozen=True)
class TrainingArtifactManifest:
    """Record of a training run. Inference inputs are a strict subset of safe roles."""

    artifact_id: str
    seed: int
    input_data_origin: str
    fold_ids: tuple[str, ...]
    training_inputs: tuple[str, ...]
    inference_inputs: tuple[str, ...]
    weights_sha256: str
    permissions: Mapping[str, Any]
    allowlist: tuple[str, ...] = ()
    authorization_artifact: Mapping[str, Any] | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.artifact_id, str) or not self.artifact_id.strip():
            raise ContractError("artifact_id must be a non-empty string")
        if isinstance(self.seed, bool) or not isinstance(self.seed, int) or self.seed < 0:
            raise ContractError("seed must be a nonnegative int")
        hash_ok = isinstance(self.weights_sha256, str) and _SHA256.fullmatch(self.weights_sha256)
        if not hash_ok:
            raise ContractError("weights_sha256 must be 64 hex characters")
        origin = _origin(self.input_data_origin)
        folds = _ids(self.fold_ids, "fold_ids")
        training_inputs = _ids(self.training_inputs, "training_inputs")
        inference_inputs = _ids(self.inference_inputs, "inference_inputs")
        checked = check_permissions(
            self.permissions,
            allowlist=self.allowlist,
            authorization_artifact=self.authorization_artifact,
        )
        assert_inference_inputs(
            tuple(DataRef(role, "alias://inference-manifest") for role in inference_inputs)
        )
        object.__setattr__(self, "input_data_origin", origin)
        object.__setattr__(self, "fold_ids", folds)
        object.__setattr__(self, "training_inputs", training_inputs)
        object.__setattr__(self, "inference_inputs", inference_inputs)
        object.__setattr__(self, "weights_sha256", self.weights_sha256.lower())
        object.__setattr__(self, "permissions", checked)
        object.__setattr__(self, "allowlist", tuple(self.allowlist))
