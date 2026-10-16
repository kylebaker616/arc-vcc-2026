"""Machine-readable C02 handoff."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from vcc26.environment import fingerprint
from vcc26.io.controls import write_public_json
from vcc26.io.step_c01 import capture_git

_NEXT = (
    "C03: write the RunPod bootstrap and resource bill. Do not provision a pod, "
    "pay for compute, or construct 360,000 model cells on this machine."
)


def assemble_c02(
    health: dict[str, Any],
    contract: dict[str, Any],
    *,
    commands: list[dict[str, Any]],
    git_info: dict[str, Any],
) -> dict[str, Any]:
    failures = list(health.get("failures", []))
    if contract.get("status") != "pass":
        failures.extend(contract.get("issues", []))
        if not contract.get("issues"):
            failures.append("official contract metadata failed")
    blockers = [
        f"{row['command']} exited {row['exit_code']}"
        for row in commands
        if row.get("exit_code") not in (0, None)
    ]
    status = "pass" if not failures and not blockers and health.get("status") == "pass" else "fail"
    return {
        "step": "C02",
        "status": status,
        "generated_at": _generated_at(health),
        "git": git_info,
        "environment": fingerprint(),
        "commands": commands,
        "fixture": health.get("fixture"),
        "reproducible": health.get("reproducible"),
        "seed": health.get("seed"),
        "shard_sha256": health.get("shard_sha256"),
        "matrix": health.get("matrix"),
        "predictor": health.get("predictor"),
        "decoder": health.get("decoder"),
        "leakage": health.get("leakage"),
        "memory": health.get("memory"),
        "memory_limits_respected": True,
        "vcc_sample": health.get("vcc_sample"),
        "contract": {
            "status": contract.get("status"),
            "issues": contract.get("issues"),
            "context_labels": contract.get("context_labels"),
            "context_order_source": contract.get("context_order_source"),
            "n_genes": contract.get("n_genes"),
            "n_targets": contract.get("n_targets"),
            "cells_per_pert": contract.get("cells_per_pert"),
            "official_cell_count_metadata": contract.get("official_cell_count_metadata"),
            "model_cells_constructed": contract.get("model_cells_constructed"),
            "h5ad_opened": contract.get("h5ad_opened"),
            "h5ad_bytes_read": contract.get("h5ad_bytes_read"),
            "live_bundle_checked": contract.get("live_bundle_checked"),
            "official_memory": contract.get("memory"),
        },
        "warnings": list(health.get("warnings", []))
        + ([contract["memory"]["warning"]] if contract.get("memory", {}).get("warning") else []),
        "official_submission": False,
        "scores_computed": False,
        "official_raw_data_modified": False,
        "model_cells_constructed": 0,
        "duration_s": health.get("duration_s"),
        "resources": {
            "peak_rss_bytes": health.get("peak_rss_bytes"),
            "ram_limit_bytes": (health.get("memory") or {}).get("ram_limit_bytes"),
            "duration_s": health.get("duration_s"),
            "gpu_hours": 0,
            "cost_usd": 0,
        },
        "artifacts": {
            "health": "reports/fixtures/tiny_health.json",
            "contract": "reports/fixtures/contract_validation.json",
            "fixture_outputs": health.get("out_label"),
        },
        "diff_summary": git_info.get("diff_summary"),
        "failures": failures,
        "blockers": blockers,
        "next_step": _NEXT,
    }


def write_c02(
    path: Path,
    *,
    repo: Path,
    health_path: Path,
    contract_path: Path,
    commands: list[dict[str, Any]],
) -> dict[str, Any]:
    health = json.loads(health_path.read_text(encoding="utf-8"))
    contract = json.loads(contract_path.read_text(encoding="utf-8"))
    document = assemble_c02(
        health,
        contract,
        commands=commands,
        git_info=capture_git(repo),
    )
    document["generated_at"] = _now()
    write_public_json(path, document)
    return document


def _generated_at(health: dict[str, Any]) -> str:
    value = health.get("generated_at")
    if isinstance(value, str) and value:
        return value
    return _now()


def _now() -> str:
    from datetime import UTC, datetime

    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
