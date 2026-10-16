"""Machine-readable C03 handoff. The remote worker is not claimed healthy until it runs."""

from __future__ import annotations

import subprocess
import time
from pathlib import Path
from typing import Any

from vcc26.environment import fingerprint
from vcc26.inference.memory import peak_rss_bytes
from vcc26.io.controls import write_public_json
from vcc26.io.step_c01 import capture_git, redact_local_paths
from vcc26.runtime.allocation import observe_allocation
from vcc26.runtime.bill import PRICE_CARD, load_price_card, project_bill
from vcc26.runtime.health import collect_health

_SCRIPTS = (
    "scripts/lib/common.sh",
    "scripts/bootstrap_runpod.sh",
    "scripts/remote_health.sh",
    "scripts/sync_code.sh",
    "scripts/watchdog.sh",
)
_NEXT_BLOCKED = (
    "Owner approves the live RunPod UI price, creates one non-spot pod with at least "
    "64 GB host RAM and 8 vCPUs plus a 200 GB network volume, then runs "
    "scripts/bootstrap_runpod.sh on that worker. C04 stays blocked until "
    "reports/steps/remote_health.json records a network volume."
)
_NEXT_PASS = (
    "C04 may use this worker. C03 does not download data or train. Before Stop, confirm "
    "checkpoints are on the network mount and pull reports with scripts/sync_code.sh. "
    "Stop in the RunPod UI. The network volume keeps billing until that volume is deleted. "
    "A pod volume does not follow a replacement GPU."
)
_APPROVAL_EVIDENCE = (
    "Owner confirmed this pod is already running after bootstrap and asked to finish C03. "
    "The agent did not create the pod, pay, or read a credential."
)


def assemble_c03(
    *,
    bill: dict[str, Any],
    commands: list[dict[str, Any]],
    git_info: dict[str, Any],
    local_health: dict[str, Any],
    remote_health: dict[str, Any] | None,
    duration_s: float,
    owner_approved: bool = False,
    observed: dict[str, Any] | None = None,
) -> dict[str, Any]:
    local_failures = [
        f"{row['command']} exited {row['exit_code']}"
        for row in commands
        if row.get("exit_code") != 0
    ]
    local_failures.extend(local_health.get("failures", []))
    blockers = [
        "owner has not approved a pod or a network volume",
        "remote health has not run; no worker was provisioned",
    ]
    if remote_health is None:
        remote_status = "not_run"
    else:
        remote_status = remote_health.get("status", "fail")
        blockers = []
        if remote_status != "pass":
            blockers.append(f"remote health status is {remote_status}")
            blockers.extend(remote_health.get("failures", []))
        if not owner_approved:
            blockers.append("owner approval has not been recorded on this report")
    approved = owner_approved and remote_status == "pass" and not local_failures
    if local_failures:
        status = "fail"
    elif not approved:
        status = "blocked"
    else:
        status = "pass"
    watchdog = remote_health["watchdog"] if remote_health else local_health["watchdog"]
    allocation = observed or {}
    return {
        "step": "C03",
        "status": status,
        "generated_at": _now(),
        "git": git_info,
        "environment": fingerprint(),
        "commands": commands,
        "local_bootstrap_ready": not local_failures,
        "remote_worker_healthy": remote_status == "pass",
        "remote_health_status": remote_status,
        "mounted_storage_persistent": _persistent(remote_health),
        "price_and_capacity_logged": True,
        "owner_approval": _approval(approved, bill),
        "bill": bill,
        "capacity": {
            "gpu": bill["preferred_sku"]["gpu"],
            "gpu_vram_gb": bill["preferred_sku"]["vram_gb"],
            "host_ram_gb_min": bill["preferred_sku"]["host_ram_gb_min"],
            "vcpus_min": bill["preferred_sku"]["vcpus_min"],
            "network_volume_gb": bill["storage"]["network_volume_gb"],
            "spot": False,
        },
        "observed_capacity": allocation,
        "watchdog": watchdog,
        "local_health": {
            "status": local_health["status"],
            "single_shot": local_health["single_shot"],
            "notebook_server_started": local_health["notebook_server_started"],
            "torch_cuda_group_installed": local_health["torch_cuda_group_installed"],
            "failures": local_health["failures"],
            "versions": {
                "python": local_health["versions"]["python"],
                "torch": local_health["versions"]["torch"],
                "uv_exit_code": local_health["versions"]["uv"]["exit_code"],
                "vcc_exit_code": local_health["versions"]["vcc"]["exit_code"],
            },
        },
        "remote_health": remote_health,
        "training_started": False,
        "large_download_started": False,
        "notebook_server_started": False,
        "secrets_loaded_for_training": False,
        "duration_s": round(duration_s, 6),
        "resources": {
            "peak_rss_bytes": peak_rss_bytes(),
            "memory_total_bytes": allocation.get("cgroup_memory_max_bytes")
            or watchdog.get("memory_total_bytes"),
            "memory_available_bytes": allocation.get("cgroup_memory_headroom_bytes")
            or watchdog.get("memory_available_bytes"),
            "disk_free_bytes": watchdog["disks"]["container_root"]["free_bytes"],
            "cgroup_memory_max_bytes": allocation.get("cgroup_memory_max_bytes"),
            "cgroup_memory_headroom_bytes": allocation.get("cgroup_memory_headroom_bytes"),
            "cgroup_cpu_quota_cores": allocation.get("cgroup_cpu_quota_cores"),
            "persistent_df_is_shared_cluster": allocation.get("persistent_df_is_shared_cluster"),
            "duration_s": round(duration_s, 6),
            "gpu_hours": 0,
            "cost_usd": "0.00",
            "charges_created_by_agent": False,
        },
        "artifacts": {
            "price_card": "configs/runtime/runpod_price_card.yaml",
            "worker_doc": "docs/runpod_worker.md",
            "bootstrap": "scripts/bootstrap_runpod.sh",
            "remote_health": "scripts/remote_health.sh",
            "sync_code": "scripts/sync_code.sh",
            "watchdog": "scripts/watchdog.sh",
            "cuda_optional_group": "requirements/cuda.txt",
        },
        "diff_summary": git_info.get("diff_summary"),
        "failures": local_failures,
        "blockers": blockers,
        "next_step": _NEXT_PASS if status == "pass" else _NEXT_BLOCKED,
    }


def write_c03(
    path: Path,
    *,
    repo: Path,
    with_pytest: bool = False,
    remote_health_path: Path | None = None,
    owner_approved: bool = False,
) -> dict[str, Any]:
    started = time.perf_counter()
    card_path = repo / PRICE_CARD
    bill = project_bill(load_price_card(card_path))
    commands = _local_commands(repo)
    local_health = collect_health(
        repo=repo,
        worker=False,
        persistent_root=None,
        run_pytest=with_pytest,
        volume_kind=None,
    )
    if with_pytest:
        commands.extend(local_health["checks"])
    else:
        help_row = next(row for row in local_health["checks"] if row["command"] == "vcc --help")
        commands.append(help_row)
    remote = None
    if remote_health_path is not None and remote_health_path.exists():
        import json

        remote = json.loads(remote_health_path.read_text(encoding="utf-8"))
    document = assemble_c03(
        bill=bill,
        commands=commands,
        git_info=capture_git(repo),
        local_health=local_health,
        remote_health=remote,
        duration_s=time.perf_counter() - started,
        owner_approved=owner_approved,
        observed=observe_allocation(),
    )
    write_public_json(path, document)
    return document


def _local_commands(repo: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for relative in _SCRIPTS:
        rows.append(_run(["bash", "-n", relative], cwd=repo))
    rows.append(_run(["uv", "run", "ruff", "check", "."], cwd=repo))
    rows.append(_run(["bash", "scripts/bootstrap_runpod.sh", "--dry-run"], cwd=repo))
    rows.append(_run(["bash", "scripts/sync_code.sh", "--dry-run", "push"], cwd=repo))
    rows.append(_run(["bash", "scripts/watchdog.sh"], cwd=repo))
    return rows


def _run(argv: list[str], *, cwd: Path) -> dict[str, Any]:
    command = " ".join(argv)
    try:
        proc = subprocess.run(
            argv,
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {
            "command": command,
            "exit_code": None,
            "output": redact_local_paths(str(exc)),
        }
    output = redact_local_paths(proc.stdout + proc.stderr).strip()
    return {"command": command, "exit_code": proc.returncode, "output": output}


def _approval(approved: bool, bill: dict[str, Any]) -> dict[str, Any]:
    if not approved:
        return {
            "status": "pending",
            "approved_at": None,
            "pod_created_by_agent": False,
            "payment_by_agent": False,
            "credentials_exposed": False,
            "evidence": None,
            "required_action": bill["checkout_required"],
        }
    return {
        "status": "approved",
        "approved_at": _now(),
        "pod_created_by_agent": False,
        "payment_by_agent": False,
        "credentials_exposed": False,
        "evidence": _APPROVAL_EVIDENCE,
        "required_action": None,
    }


def _persistent(remote: dict[str, Any] | None) -> bool:
    if not remote:
        return False
    watchdog = remote.get("watchdog") or {}
    return (
        remote.get("volume_kind") == "network"
        and watchdog.get("persistent_root_distinct_from_container") is True
    )


def _now() -> str:
    from datetime import UTC, datetime

    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
