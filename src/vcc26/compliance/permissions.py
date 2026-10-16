"""Fail-closed competition permissions.

Disputed flags stay at the conservative defaults unless the caller supplies both
an explicit allowlist and an authorization artifact that names each changed flag.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import yaml

from vcc26.errors import ComplianceError

CONSERVATIVE_DEFAULTS: dict[str, Any] = {
    "challenge_phase": "validation",
    "retrieval_mode": "weights_only",
    "pie_enabled": False,
    "decoder_mode": "distribution_faithful",
    "ntc_mode": "fit_and_sample",
    "resource_mode": "personal",
    "require_written_permission_for_optional": True,
    "log_artifact_licenses": True,
    "forbid_experimental_response_files_in_inference": True,
    "forbid_literal_ntc_row_copy": True,
}

_FIELD_TYPES: dict[str, type] = {
    "challenge_phase": str,
    "retrieval_mode": str,
    "pie_enabled": bool,
    "decoder_mode": str,
    "ntc_mode": str,
    "resource_mode": str,
    "require_written_permission_for_optional": bool,
    "log_artifact_licenses": bool,
    "forbid_experimental_response_files_in_inference": bool,
    "forbid_literal_ntc_row_copy": bool,
}

# Values other than the conservative default. Each one needs allowlist + artifact.
OPTIONAL_WITH_AUTH: dict[str, frozenset[object]] = {
    "retrieval_mode": frozenset({"trained_memory"}),
    "pie_enabled": frozenset({True}),
    "decoder_mode": frozenset({"metric_calibrated"}),
    "ntc_mode": frozenset({"transform_and_resample", "literal_copy", "copy_rows"}),
    "resource_mode": frozenset({"employer_cleared"}),
    "require_written_permission_for_optional": frozenset({False}),
    "log_artifact_licenses": frozenset({False}),
    "forbid_experimental_response_files_in_inference": frozenset({False}),
    "forbid_literal_ntc_row_copy": frozenset({False}),
}

LITERAL_NTC_MODES = frozenset({"literal_copy", "copy_rows"})
_PHASES = frozenset({"validation", "final"})
_ARTIFACT_FIELDS = ("artifact_id", "issuer", "verbatim_scope", "authorizes")


def default_permissions_path() -> Path:
    return Path("configs/compliance/permissions.yaml")


def load_permissions(path: str | Path) -> dict[str, Any]:
    file_path = Path(path)
    if not file_path.is_file():
        raise ComplianceError(f"permissions file is missing: {file_path}")
    with file_path.open("r", encoding="utf-8") as handle:
        loaded = yaml.safe_load(handle)
    if not isinstance(loaded, dict):
        raise ComplianceError("permissions file must contain a mapping")
    return loaded


def _artifact_well_formed(artifact: Mapping[str, Any]) -> bool:
    for field in _ARTIFACT_FIELDS:
        if field not in artifact:
            return False
    identity_ok = all(
        isinstance(artifact[field], str) and artifact[field].strip()
        for field in _ARTIFACT_FIELDS[:3]
    )
    if not identity_ok:
        return False
    authorizes = artifact["authorizes"]
    if not isinstance(authorizes, Sequence) or isinstance(authorizes, (str, bytes)):
        return False
    if any(not isinstance(item, str) for item in authorizes):
        return False
    return set(authorizes) <= set(CONSERVATIVE_DEFAULTS)


def _artifact_authorizes(artifact: Mapping[str, Any] | None, flag: str) -> bool:
    if artifact is None or not _artifact_well_formed(artifact):
        return False
    return flag in set(artifact["authorizes"])


def check_permissions(
    permissions: Mapping[str, Any] | None = None,
    *,
    path: str | Path | None = None,
    allowlist: Sequence[str] | None = None,
    authorization_artifact: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Validate permissions. Raise ComplianceError instead of softening a flag.

    ``require_written_permission_for_optional: false`` does not disable this
    gate. That assignment is itself a disputed flag.
    """

    if (permissions is None) == (path is None):
        raise ComplianceError("pass a permissions mapping or a path, not both and not neither")
    if permissions is None:
        loaded = load_permissions(path if path is not None else default_permissions_path())
    else:
        if not isinstance(permissions, Mapping):
            raise ComplianceError("permissions must be a mapping")
        loaded = dict(permissions)

    violations: list[str] = []
    unauthorized: list[str] = []
    missing = [key for key in CONSERVATIVE_DEFAULTS if key not in loaded]
    extra = [key for key in loaded if key not in CONSERVATIVE_DEFAULTS]
    violations.extend(f"missing:{key}" for key in missing)
    violations.extend(f"unsupported:{key}" for key in extra)

    if allowlist is None:
        allow = frozenset()
    elif isinstance(allowlist, (str, bytes)) or not isinstance(allowlist, Sequence):
        violations.append("malformed_allowlist")
        allow = frozenset()
    else:
        allow = frozenset(allowlist)
        if any(not isinstance(item, str) for item in allow):
            violations.append("malformed_allowlist")
            allow = frozenset()
        unknown_allow = allow - set(CONSERVATIVE_DEFAULTS)
        violations.extend(f"unknown_allowlist:{item}" for item in sorted(unknown_allow))

    if authorization_artifact is not None and not _artifact_well_formed(authorization_artifact):
        violations.append("malformed_authorization_artifact")

    for key, expected in _FIELD_TYPES.items():
        if key not in loaded:
            continue
        value = loaded[key]
        if not isinstance(value, expected):
            violations.append(f"type:{key}")

    data = dict(loaded)
    for key, default in CONSERVATIVE_DEFAULTS.items():
        if key not in data or not isinstance(data[key], _FIELD_TYPES[key]):
            continue
        value = data[key]
        if value == default:
            continue
        if key == "challenge_phase" and value in _PHASES:
            continue
        permitted = OPTIONAL_WITH_AUTH.get(key, frozenset())
        if value not in permitted:
            violations.append(f"unsupported:{key}")
            continue
        listed = key in allow
        authorized = _artifact_authorizes(authorization_artifact, key)
        if not (listed and authorized):
            unauthorized.append(key)

    ntc_mode = data.get("ntc_mode")
    forbid_copy = data.get("forbid_literal_ntc_row_copy")
    if ntc_mode in LITERAL_NTC_MODES and forbid_copy is True:
        violations.append("literal_ntc_blocked_by_forbid_flag")

    if violations or unauthorized:
        parts: list[str] = []
        if violations:
            parts.append("rejected: " + ", ".join(violations))
        if unauthorized:
            parts.append(
                "fail closed; needs explicit allowlist and authorization artifact: "
                + ", ".join(unauthorized)
            )
        raise ComplianceError(
            "; ".join(parts),
            violations=tuple([*violations, *unauthorized]),
        )
    return data
