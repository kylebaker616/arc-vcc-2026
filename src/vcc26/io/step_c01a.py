"""Machine-readable C01A handoff.

Reported experimental metadata and independently measured control summaries
stay in separate objects. Peak RSS and wall clock live here, not in the
assay summary.
"""

from __future__ import annotations

import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from vcc26.environment import fingerprint
from vcc26.io.controls import _sha256, write_public_json
from vcc26.io.step_c01 import capture_git, redact_local_paths


def assemble_c01a(
    report: dict[str, Any],
    *,
    commands: list[dict[str, Any]],
    git_info: dict[str, Any],
    assay_command: dict[str, Any],
    artifact_sha256: dict[str, str],
) -> dict[str, Any]:
    resources = report["resources"]
    failures: list[str] = []
    if not resources["limits_respected"]:
        failures.append("local memory limit was not respected")
    measured = report["independently_measured"]
    gene_order = measured["official_gene_order"]
    target_panel = measured["target_panel"]
    status = "fail" if failures else report["status"]
    guide_absent = any(row["field"] == "ntc_id" for row in report["missing_fields"])
    return {
        "step": "C01A",
        "status": status,
        "replaces_c01": False,
        "generated_at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "git": git_info,
        "environment": fingerprint(),
        "commands": [*commands, assay_command],
        "evidence_classes": report["evidence_classes"],
        "handoff": report["handoff"],
        "reported_experimental_metadata": report["reported_experimental_metadata"],
        "independently_measured_control_summaries": {
            "official_gene_order": {
                "count": gene_order["count"],
                "sha256": gene_order["sha256"],
                "head": gene_order["head"],
                "tail": gene_order["tail"],
                "exact_order_artifact": (
                    "reports/assay/controls_summary.json"
                    "#independently_measured.official_gene_order.exact_order"
                ),
            },
            "target_panel": {
                "count": target_panel["count"],
                "sha256": target_panel["sha256"],
                "exact_order": target_panel["exact_order"],
            },
            "comparison": report["comparison"],
        },
        "missing_fields": report["missing_fields"],
        "warnings": report["warnings"],
        "hashes": report["hashes"],
        "artifact_sha256": artifact_sha256,
        "read_mode": report["read_mode"],
        "memory_limits_respected": resources["limits_respected"],
        "resources": resources,
        "gate01": {
            "useful_evidence": status != "fail",
            "blocker_if_guide_labels_absent": False,
            "guide_labels_absent": guide_absent,
        },
        "raw_cells_in_artifact": False,
        "ground_truth_loaded": False,
        "model_trained": False,
        "cloud_compute_rented": False,
        "submission_attempted": False,
        "artifacts": {
            "controls_summary_json": "reports/assay/controls_summary.json",
            "controls_summary_csv": "reports/assay/controls_summary.csv",
        },
        "diff_summary": git_info["diff_summary"],
        "failures": failures,
        "blockers": [],
        "next_step": (
            "C02: tiny engineering fixture with a mock predictor, CSR chunk writer, "
            "and vcc26 smoke --fixture tiny. Full 360,000-cell generation stays on a later "
            "RunPod step. Later count sampling uses the measured per-context library-depth "
            "distribution in reports/assay/controls_summary.json. The reported 20,000 UMI "
            "figure stays an experiment-level metadata claim."
        ),
    }


def write_c01a(
    path: Path,
    report: dict[str, Any],
    *,
    repo: Path,
    summary_json: Path,
    summary_csv: Path,
    assay_command: dict[str, Any],
    commands: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    document = assemble_c01a(
        report,
        commands=list(commands or []),
        git_info=capture_git(repo),
        assay_command={
            **assay_command,
            "command": redact_local_paths(str(assay_command["command"])),
            "outcome": redact_local_paths(str(assay_command.get("outcome", ""))),
        },
        artifact_sha256={
            "controls_summary_json": _sha256(summary_json),
            "controls_summary_csv": _sha256(summary_csv),
        },
    )
    write_public_json(path, document)
    return document


def refresh_c01a_meta(
    path: Path,
    *,
    repo: Path,
    extra_commands: list[dict[str, Any]] | None = None,
    tests: dict[str, Any] | None = None,
    notes: list[str] | None = None,
) -> dict[str, Any]:
    """Refresh git status and attach commands that actually ran after the audit."""

    document = json.loads(path.read_text(encoding="utf-8"))
    document["git"] = capture_git(repo)
    document["diff_summary"] = document["git"]["diff_summary"]
    present = {row.get("command") for row in document["commands"]}
    for row in extra_commands or []:
        if row.get("command") not in present:
            document["commands"].append(row)
            present.add(row.get("command"))
    if tests is not None:
        document["tests"] = tests
    if notes is not None:
        document["notes"] = notes
    write_public_json(path, document)
    return document
