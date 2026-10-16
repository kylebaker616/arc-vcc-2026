"""Switch between the validation panel and the final panel.

Context ids and the target list always come from the bundle that was actually
opened. A/B/C and D/E/F are the default panels for those stages. This module
does not download either bundle.
"""

from __future__ import annotations

from datetime import date
from typing import Any

from vcc26.errors import FinalControlsDownloadRefused, InspectError
from vcc26.io.challenge_contract import context_labels

VALIDATION_CONTEXTS = ("A", "B", "C")
FINAL_CONTEXTS = ("D", "E", "F")
FINAL_CONTROLS_NOT_BEFORE = date(2026, 10, 22)

_VALIDATION_PARTITIONS = frozenset({"val", "validation"})
_FINAL_PARTITIONS = frozenset({"final", "test"})


def refuse_final_control_download(today: date | None = None) -> None:
    """Block a final-control download before 22 October 2026.

    Calling this on or after that date still does not download anything.
    The final bundle has to be obtained with the official CLI, outside this
    package, and then passed to ``inspect-controls`` as a different path.
    """

    current = date.today() if today is None else today
    if current < FINAL_CONTROLS_NOT_BEFORE:
        raise FinalControlsDownloadRefused(
            "final D/E/F controls are not downloaded before 2026-10-22; "
            "pass an already local bundle to inspect-controls"
        )


def infer_stage(manifest: dict[str, Any]) -> tuple[str, bool]:
    """Return ``(stage, partition_conflicts_with_context_set)``.

    ``stage`` is ``validation`` or ``final``. Labels are read in manifest
    order by the caller; this function only classifies the bundle.
    """

    labels = context_labels(manifest)
    label_set = set(labels)
    partition = str(manifest.get("partition", "")).lower()
    by_partition: str | None = None
    if partition in _VALIDATION_PARTITIONS:
        by_partition = "validation"
    elif partition in _FINAL_PARTITIONS:
        by_partition = "final"
    by_labels: str | None = None
    if label_set == set(VALIDATION_CONTEXTS):
        by_labels = "validation"
    elif label_set == set(FINAL_CONTEXTS):
        by_labels = "final"
    if by_partition is None and by_labels is None:
        raise InspectError(
            "bundle stage is unknown; partition must be val or final, "
            "or contexts must be the A/B/C or D/E/F panel"
        )
    if by_partition is not None and by_labels is not None and by_partition != by_labels:
        return by_partition, True
    if by_partition is not None:
        return by_partition, False
    assert by_labels is not None
    return by_labels, False


def source_root_alias(stage: str) -> str:
    if stage == "final":
        return "${VCC_DATA_ROOT_FINAL}"
    if stage == "validation":
        return "${VCC_DATA_ROOT}"
    raise InspectError(f"no source alias for stage {stage}")


def phase_switch_plan(active_stage: str) -> dict[str, Any]:
    """Describe the other phase without fetching it."""

    if active_stage not in {"validation", "final"}:
        raise InspectError(f"unknown stage {active_stage}")
    other = "final" if active_stage == "validation" else "validation"
    return {
        "active_stage": active_stage,
        "switch_to": other,
        "validation_bundle_env": "VCC_DATA_ROOT",
        "final_bundle_env": "VCC_DATA_ROOT_FINAL",
        "validation_contexts_default": list(VALIDATION_CONTEXTS),
        "final_contexts_default": list(FINAL_CONTEXTS),
        "context_order": "phase manifest order",
        "target_panel": "pert_counts.csv inside the bundle for that phase",
        "final_controls_not_before": FINAL_CONTROLS_NOT_BEFORE.isoformat(),
        "final_download_attempted": False,
        "final_download_implemented": False,
    }
