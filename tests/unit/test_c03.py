from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest
import yaml

from vcc26.cli import main
from vcc26.io.step_c03 import assemble_c03
from vcc26.runtime.bill import load_price_card, project_bill
from vcc26.runtime.health import _worker_issues
from vcc26.runtime.watchdog import collect_watchdog

_FORBIDDEN = ("jupyter", "nohup", "runpodctl", "api.runpod.io", "while true", "tail -f")


def test_price_card_projects_the_published_3090_bill(repo_root: Path) -> None:
    card = load_price_card(repo_root / "configs/runtime/runpod_price_card.yaml")
    bill = project_bill(card)
    sku = bill["preferred_sku"]
    assert sku["gpu"] == "RTX 3090"
    assert sku["gpu_usd_per_hour"] == "0.22"
    assert sku["host_ram_gb_min"] == 64
    assert sku["vcpus_min"] == 8
    assert sku["host_ram_usd_per_hour"] == "0.00"
    assert sku["vcpu_usd_per_hour"] == "0.00"
    assert sku["spot"] is False
    assert bill["storage"]["network_volume_gb"] == 200
    assert bill["storage"]["network_usd_per_gb_month"] == "0.07"
    assert bill["storage"]["pod_volume_gb"] == 0
    bootstrap = bill["scenarios"]["c03_bootstrap"]
    assert bootstrap["gpu_usd"] == "0.22"
    assert bootstrap["network_volume_usd"] == "6.44"
    assert bootstrap["total_usd"] == "6.67"
    assert bootstrap["authorized"] is False
    month = bill["scenarios"]["network_volume_full_month_plus_one_gpu_hour"]
    assert month["network_volume_usd"] == "14.00"
    assert month["total_usd"] == "14.22"
    later = bill["scenarios"]["later_gate_not_authorized"]
    assert later["gpu_hours"] == 20
    assert later["total_usd"] == "10.93"
    assert later["authorized"] is False
    fallback = bill["scenarios"]["fallback_4090_if_3090_lacks_host_ram"]
    assert fallback["gpu_usd_per_hour"] == "0.34"
    assert bill["agent_may_provision"] is False
    assert bill["quote"] is False


def test_runpod_config_points_at_the_optional_cuda_group(repo_root: Path) -> None:
    with (repo_root / "configs/runtime/runpod.yaml").open(encoding="utf-8") as handle:
        remote = yaml.safe_load(handle)
    project = (repo_root / "pyproject.toml").read_text(encoding="utf-8")
    assert "torch" not in project.lower()
    assert remote["torch_cuda_installed_by_default"] is False
    assert remote["starts_notebook_server"] is False
    assert remote["accepted_volume_kind"] == "network"
    cuda = (repo_root / remote["torch_cuda_optional_group"]).read_text(encoding="utf-8")
    assert "torch==2.14.1" in cuda
    bootstrap = (repo_root / "scripts/bootstrap_runpod.sh").read_text(encoding="utf-8")
    assert "uv sync --frozen" in bootstrap
    assert "uv sync --group cuda" not in bootstrap
    assert 'if [[ "$WITH_CUDA" -eq 1 ]]' in bootstrap


def test_scripts_are_single_shot_and_do_not_sync_data(repo_root: Path) -> None:
    excludes = (repo_root / "scripts/rsync-excludes.txt").read_text(encoding="utf-8")
    for pattern in ("*.h5ad", "*.vcc", ".env", "checkpoints/", "data/raw/", "*.pem"):
        assert pattern in excludes
    for relative in (
        "scripts/lib/common.sh",
        "scripts/bootstrap_runpod.sh",
        "scripts/remote_health.sh",
        "scripts/sync_code.sh",
        "scripts/watchdog.sh",
    ):
        text = (repo_root / relative).read_text(encoding="utf-8")
        for forbidden in _FORBIDDEN:
            assert forbidden not in text
        proc = subprocess.run(
            ["bash", "-n", relative],
            cwd=repo_root,
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, proc.stderr


def test_dry_run_does_not_connect_or_print_a_home_path(repo_root: Path) -> None:
    bootstrap = subprocess.run(
        ["bash", "scripts/bootstrap_runpod.sh", "--dry-run"],
        cwd=repo_root,
        capture_output=True,
        text=True,
        check=False,
    )
    assert bootstrap.returncode == 0
    assert "cuda group skipped" in bootstrap.stdout
    assert "no pod" in bootstrap.stdout
    sync = subprocess.run(
        ["bash", "scripts/sync_code.sh", "--dry-run", "push"],
        cwd=repo_root,
        capture_output=True,
        text=True,
        check=False,
    )
    assert sync.returncode == 0
    assert "no connection opened" in sync.stdout
    combined = bootstrap.stdout + sync.stdout
    assert "/Users/" not in combined
    assert "/home/" not in combined


def test_watchdog_reports_capacity_without_a_home_path() -> None:
    snapshot = collect_watchdog()
    encoded = json.dumps(snapshot)
    assert snapshot["single_shot"] is True
    assert snapshot["notebook_server_started"] is False
    assert snapshot["disks"]["container_root"]["free_bytes"] > 0
    assert snapshot["cpu_count"] is not None
    assert snapshot["open_file_limit_soft"] > 0
    assert "/Users/" not in encoded
    assert "/home/" not in encoded


def test_worker_health_rejects_the_container_disk() -> None:
    failures, warnings = _worker_issues(
        {"persistent_root_distinct_from_container": False},
        Path("/workspace"),
        "network",
    )
    assert failures == ["persistent root is on the container filesystem"]
    assert warnings == []
    pod_failures, pod_warnings = _worker_issues(
        {"persistent_root_distinct_from_container": True},
        Path("/workspace"),
        "pod",
    )
    assert pod_failures == []
    assert pod_warnings


def test_c03_report_stays_blocked_until_the_owner_provisions(repo_root: Path) -> None:
    bill = project_bill(load_price_card(repo_root / "configs/runtime/runpod_price_card.yaml"))
    local = {
        "status": "not_a_worker",
        "single_shot": True,
        "notebook_server_started": False,
        "torch_cuda_group_installed": False,
        "failures": [],
        "versions": {
            "python": "3.12.13",
            "torch": "not_installed",
            "uv": {"exit_code": 0},
            "vcc": {"exit_code": 0},
        },
        "watchdog": {
            "memory_total_bytes": 8,
            "memory_available_bytes": 1,
            "disks": {"container_root": {"free_bytes": 10}},
        },
    }
    document = assemble_c03(
        bill=bill,
        commands=[{"command": "bash -n scripts/bootstrap_runpod.sh", "exit_code": 0, "output": ""}],
        git_info={"sha": None, "diff_summary": "local"},
        local_health=local,
        remote_health=None,
        duration_s=0.1,
    )
    assert document["status"] == "blocked"
    assert document["remote_worker_healthy"] is False
    assert document["mounted_storage_persistent"] is False
    assert document["owner_approval"]["status"] == "pending"
    assert document["owner_approval"]["pod_created_by_agent"] is False
    assert document["resources"]["gpu_hours"] == 0
    assert document["resources"]["cost_usd"] == "0.00"
    assert document["price_and_capacity_logged"] is True
    assert document["notebook_server_started"] is False


def test_c03_passes_only_after_remote_health_and_owner_approval(repo_root: Path) -> None:
    bill = project_bill(load_price_card(repo_root / "configs/runtime/runpod_price_card.yaml"))
    local = {
        "status": "not_a_worker",
        "single_shot": True,
        "notebook_server_started": False,
        "torch_cuda_group_installed": False,
        "failures": [],
        "versions": {
            "python": "3.12.11",
            "torch": "not_installed",
            "uv": {"exit_code": 0},
            "vcc": {"exit_code": 0},
        },
        "watchdog": {
            "memory_total_bytes": 8,
            "memory_available_bytes": 1,
            "disks": {"container_root": {"free_bytes": 10}},
        },
    }
    remote = {
        "status": "pass",
        "volume_kind": "network",
        "failures": [],
        "watchdog": {
            "persistent_root_distinct_from_container": True,
            "memory_total_bytes": 100,
            "memory_available_bytes": 80,
            "disks": {"container_root": {"free_bytes": 30}},
        },
    }
    waiting = assemble_c03(
        bill=bill,
        commands=[],
        git_info={"sha": "abc", "diff_summary": "clean"},
        local_health=local,
        remote_health=remote,
        duration_s=1.0,
    )
    assert waiting["status"] == "blocked"
    assert waiting["owner_approval"]["status"] == "pending"
    assert "owner approval has not been recorded on this report" in waiting["blockers"]
    approved = assemble_c03(
        bill=bill,
        commands=[],
        git_info={"sha": "abc", "diff_summary": "clean"},
        local_health=local,
        remote_health=remote,
        duration_s=1.0,
        owner_approved=True,
        observed={"cgroup_cpu_quota_cores": 40.86, "secrets_read": False},
    )
    assert approved["status"] == "pass"
    assert approved["remote_worker_healthy"] is True
    assert approved["mounted_storage_persistent"] is True
    assert approved["owner_approval"]["status"] == "approved"
    assert approved["owner_approval"]["pod_created_by_agent"] is False
    assert approved["owner_approval"]["payment_by_agent"] is False
    assert approved["owner_approval"]["credentials_exposed"] is False
    assert approved["resources"]["gpu_hours"] == 0
    assert approved["resources"]["cost_usd"] == "0.00"
    assert approved["resources"]["charges_created_by_agent"] is False
    assert approved["observed_capacity"]["secrets_read"] is False
    assert approved["notebook_server_started"] is False


def test_allocation_omits_secrets(monkeypatch: pytest.MonkeyPatch) -> None:
    from vcc26.runtime.allocation import observe_allocation

    monkeypatch.setenv("RUNPOD_API_KEY", "super-secret-value")
    monkeypatch.setenv("RUNPOD_PUBLIC_IP", "203.0.113.9")
    monkeypatch.setenv("RUNPOD_POD_ID", "pod-example")
    snapshot = observe_allocation()
    encoded = json.dumps(snapshot)
    assert "super-secret-value" not in encoded
    assert "203.0.113.9" not in encoded
    assert snapshot["pod_id"] == "pod-example"
    assert snapshot["secrets_read"] is False
    assert snapshot["checkout_rate_visible_in_guest"] is False


def test_bootstrap_publishes_vcc_and_caps_threads(repo_root: Path) -> None:
    bootstrap = (repo_root / "scripts/bootstrap_runpod.sh").read_text(encoding="utf-8")
    common = (repo_root / "scripts/lib/common.sh").read_text(encoding="utf-8")
    assert "ln -sfn" in bootstrap
    assert "/usr/local/bin/vcc" in bootstrap
    assert "pod_thread_count" in bootstrap
    assert "pod_thread_count" in common
    assert "cpu.max" in common


def test_runpod_preflight_cli_writes_a_blocked_report(
    repo_root: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(repo_root)
    out = tmp_path / "C03.json"
    assert main(["runpod-preflight", "--out", str(out)]) == 0
    document = json.loads(out.read_text(encoding="utf-8"))
    assert document["step"] == "C03"
    assert document["status"] == "blocked"
    assert document["local_bootstrap_ready"] is True
    assert document["bill"]["projected_c03_total_usd"] == "6.67"
    text = out.read_text(encoding="utf-8")
    assert "/Users/" not in text
    assert "/home/" not in text
