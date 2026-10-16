"""Process boundaries. Inference roles and training roles do not share response files."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

from vcc26.errors import LeakageError

ALLOWED_INFERENCE_ROLES = frozenset(
    {
        "official_control_features",
        "licensed_target_features",
        "frozen_model_weights",
        "phase_manifest",
    }
)
FORBIDDEN_INFERENCE_ROLES = frozenset(
    {
        "experimental_perturbation_response",
        "published_response_vector",
        "held_out_reference_response",
        "training_perturbation_response",
    }
)
ALLOWED_TRAIN_ROLES = ALLOWED_INFERENCE_ROLES | FORBIDDEN_INFERENCE_ROLES
RESPONSE_URI_MARKERS = (
    "experimental_perturbation_response",
    "experimental_response",
    "perturbation_response",
    "published_response",
    "reference_response",
    "held_out_reference",
)


@dataclass(frozen=True)
class DataRef:
    role: str
    uri: str


def default_inference_refs() -> tuple[DataRef, ...]:
    return (
        DataRef("official_control_features", "alias://VCC_DATA_ROOT/controls"),
        DataRef("licensed_target_features", "alias://target-priors"),
        DataRef("frozen_model_weights", "alias://untrained-weights"),
        DataRef("phase_manifest", "alias://phase-manifest"),
    )


def assert_inference_inputs(refs: Sequence[DataRef]) -> None:
    violations: list[str] = []
    for ref in refs:
        if not isinstance(ref.uri, str) or not ref.uri:
            violations.append("inference input uri is empty")
            continue
        if ref.role not in ALLOWED_INFERENCE_ROLES or ref.role in FORBIDDEN_INFERENCE_ROLES:
            violations.append(f"role {ref.role} is not allowed at inference")
        lowered = ref.uri.casefold()
        if any(marker in lowered for marker in RESPONSE_URI_MARKERS):
            violations.append(f"uri names an experimental response file: {ref.uri}")
    if violations:
        raise LeakageError(
            "final prediction must not read experimental perturbation-response files: "
            + "; ".join(violations),
            violations=tuple(violations),
        )


def assert_train_inputs(refs: Sequence[DataRef]) -> None:
    """Accept training-only response roles. This function does not open them."""

    violations: list[str] = []
    for ref in refs:
        if ref.role not in ALLOWED_TRAIN_ROLES:
            violations.append(f"unknown training role {ref.role}")
        if not isinstance(ref.uri, str) or not ref.uri:
            violations.append("training input uri is empty")
    if violations:
        raise LeakageError("; ".join(violations), violations=tuple(violations))


def screen_inference_inputs(
    refs: Sequence[DataRef],
    *,
    reader: Callable[[DataRef], object] | None = None,
) -> None:
    """Validate every input before an optional reader runs."""

    assert_inference_inputs(refs)
    if reader is None:
        return
    for ref in refs:
        reader(ref)
