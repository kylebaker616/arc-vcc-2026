from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from vcc26.compliance.permissions import CONSERVATIVE_DEFAULTS, check_permissions
from vcc26.errors import ComplianceError


def _artifact(*flags: str) -> dict[str, object]:
    return {
        "artifact_id": "org-reply-2026-10-20",
        "issuer": "help@virtualcellchallenge.org",
        "verbatim_scope": "Named flags only. This fixture is not a real organizer reply.",
        "authorizes": list(flags),
    }


def test_default_permissions_yaml_matches_code_and_passes(repo_root: Path) -> None:
    with (repo_root / "configs/compliance/permissions.yaml").open(encoding="utf-8") as handle:
        loaded = yaml.safe_load(handle)
    assert loaded == CONSERVATIVE_DEFAULTS
    assert check_permissions(path=repo_root / "configs/compliance/permissions.yaml") == loaded


def test_rejects_pie_enabled_without_authorization() -> None:
    flags = dict(CONSERVATIVE_DEFAULTS)
    flags["pie_enabled"] = True
    with pytest.raises(ComplianceError, match="pie_enabled"):
        check_permissions(flags)


def test_rejects_trained_memory_without_authorization() -> None:
    flags = dict(CONSERVATIVE_DEFAULTS)
    flags["retrieval_mode"] = "trained_memory"
    with pytest.raises(ComplianceError, match="retrieval_mode"):
        check_permissions(flags)


def test_rejects_literal_ntc_copy_without_authorization() -> None:
    flags = dict(CONSERVATIVE_DEFAULTS)
    flags["ntc_mode"] = "literal_copy"
    flags["forbid_literal_ntc_row_copy"] = False
    with pytest.raises(ComplianceError, match="allowlist and authorization artifact"):
        check_permissions(flags)


def test_allowlist_alone_does_not_permit_pie() -> None:
    flags = dict(CONSERVATIVE_DEFAULTS)
    flags["pie_enabled"] = True
    with pytest.raises(ComplianceError, match="pie_enabled"):
        check_permissions(flags, allowlist=["pie_enabled"])


def test_artifact_alone_does_not_permit_retrieval() -> None:
    flags = dict(CONSERVATIVE_DEFAULTS)
    flags["retrieval_mode"] = "trained_memory"
    with pytest.raises(ComplianceError, match="retrieval_mode"):
        check_permissions(flags, authorization_artifact=_artifact("retrieval_mode"))


def test_literal_copy_stays_blocked_while_the_forbid_flag_is_true() -> None:
    flags = dict(CONSERVATIVE_DEFAULTS)
    flags["ntc_mode"] = "literal_copy"
    with pytest.raises(ComplianceError, match="literal_ntc_blocked_by_forbid_flag"):
        check_permissions(
            flags,
            allowlist=["ntc_mode"],
            authorization_artifact=_artifact("ntc_mode"),
        )


def test_allowlist_and_artifact_permit_only_the_named_override() -> None:
    pie = dict(CONSERVATIVE_DEFAULTS)
    pie["pie_enabled"] = True
    allowed = check_permissions(
        pie,
        allowlist=["pie_enabled"],
        authorization_artifact=_artifact("pie_enabled"),
    )
    assert allowed["pie_enabled"] is True
    assert allowed["retrieval_mode"] == "weights_only"

    copying = dict(CONSERVATIVE_DEFAULTS)
    copying["ntc_mode"] = "literal_copy"
    copying["forbid_literal_ntc_row_copy"] = False
    both = ["ntc_mode", "forbid_literal_ntc_row_copy"]
    opened = check_permissions(
        copying,
        allowlist=both,
        authorization_artifact=_artifact(*both),
    )
    assert opened["ntc_mode"] == "literal_copy"
    with pytest.raises(ComplianceError):
        check_permissions(
            copying,
            allowlist=["ntc_mode"],
            authorization_artifact=_artifact("ntc_mode", "forbid_literal_ntc_row_copy"),
        )


def test_unknown_flag_and_missing_file_fail_closed(tmp_path: Path) -> None:
    flags = dict(CONSERVATIVE_DEFAULTS)
    flags["surprise"] = True
    with pytest.raises(ComplianceError, match="unsupported:surprise"):
        check_permissions(flags)
    with pytest.raises(ComplianceError, match="missing"):
        check_permissions(path=tmp_path / "permissions.yaml")
