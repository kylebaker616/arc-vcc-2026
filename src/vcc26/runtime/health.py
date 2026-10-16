"""One-shot remote health check. It does not start a server or a second workload."""

from __future__ import annotations

import argparse
import importlib.util
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

from vcc26.environment import fingerprint
from vcc26.io.controls import write_public_json
from vcc26.io.step_c01 import capture_git, redact_local_paths
from vcc26.runtime.watchdog import collect_watchdog

_SECRET_MARKERS = ("TOKEN", "SECRET", "PASSWORD", "KEY")


def collect_health(
    *,
    repo: Path,
    worker: bool,
    persistent_root: Path | None,
    run_pytest: bool,
    volume_kind: str | None,
) -> dict[str, Any]:
    started = time.perf_counter()
    watchdog = collect_watchdog(persistent_root=persistent_root, started_at=started)
    versions = _versions()
    checks: list[dict[str, Any]] = []
    if run_pytest:
        checks.append(_run(["uv", "run", "pytest", "-q"], cwd=repo, timeout=600))
    checks.append(_run(["vcc", "--help"], cwd=repo, timeout=60))
    failures: list[str] = []
    warnings: list[str] = []
    if worker and not sys.platform.startswith("linux"):
        failures.append("worker health runs on Linux")
    if worker:
        worker_failures, worker_warnings = _worker_issues(watchdog, persistent_root, volume_kind)
        failures.extend(worker_failures)
        warnings.extend(worker_warnings)
    for row in checks:
        if row["exit_code"] != 0:
            failures.append(f"{row['command']} exited {row['exit_code']}")
    if versions["vcc"]["exit_code"] != 0:
        failures.append("vcc --version failed")
    if not worker:
        status = "not_a_worker"
    elif failures:
        status = "fail"
    elif warnings:
        status = "degraded"
    else:
        status = "pass"
    return {
        "kind": "remote_health" if worker else "local_preflight",
        "status": status,
        "worker": worker,
        "single_shot": True,
        "notebook_server_started": False,
        "training_started": False,
        "large_download_started": False,
        "secrets_read": False,
        "volume_kind": volume_kind,
        "warnings": warnings,
        "environment": fingerprint(),
        "git": capture_git(repo),
        "versions": versions,
        "torch_cuda_group_installed": versions["torch"] != "not_installed",
        "watchdog": watchdog,
        "checks": checks,
        "failures": failures,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="vcc26.runtime.health")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--worker", action="store_true")
    parser.add_argument("--local", action="store_true")
    parser.add_argument("--skip-pytest", action="store_true")
    parser.add_argument("--persistent-root", type=Path, default=None)
    args = parser.parse_args(argv)
    if args.worker and args.local:
        print("pass only one of --worker and --local", file=sys.stderr)
        return 2
    worker = bool(args.worker)
    root = args.persistent_root
    if root is None and os.environ.get("VCC_PERSISTENT_ROOT"):
        root = Path(os.environ["VCC_PERSISTENT_ROOT"])
    volume_kind = os.environ.get("VCC_VOLUME_KIND")
    report = collect_health(
        repo=args.repo,
        worker=worker,
        persistent_root=root,
        run_pytest=not args.skip_pytest,
        volume_kind=volume_kind,
    )
    write_public_json(args.out, report)
    print(
        f"health status={report['status']} worker={report['worker']} "
        f"failures={len(report['failures'])} "
        f"disk_free_bytes={report['watchdog']['disks']['container_root']['free_bytes']}"
    )
    return 0 if report["status"] != "fail" else 1


def _worker_issues(
    watchdog: dict[str, Any],
    persistent_root: Path | None,
    volume_kind: str | None,
) -> tuple[list[str], list[str]]:
    failures: list[str] = []
    warnings: list[str] = []
    if persistent_root is None:
        failures.append("VCC_PERSISTENT_ROOT is unset")
    elif watchdog.get("persistent_root_distinct_from_container") is not True:
        failures.append("persistent root is on the container filesystem")
    if volume_kind == "network":
        pass
    elif volume_kind == "pod":
        warnings.append(
            "pod volume survives Stop on this pod and does not move to a replacement GPU"
        )
    else:
        failures.append("VCC_VOLUME_KIND must be network or pod")
    return failures, warnings


def _versions() -> dict[str, Any]:
    torch_spec = importlib.util.find_spec("torch")
    return {
        "python": sys.version.split()[0],
        "uv": _run(["uv", "--version"], cwd=Path.cwd(), timeout=30),
        "vcc": _run(["vcc", "--version"], cwd=Path.cwd(), timeout=30),
        "torch": "not_installed" if torch_spec is None else "installed",
        "cuda_available": False if torch_spec is None else _cuda_available(),
    }


def _cuda_available() -> bool:
    try:
        import torch
    except ImportError:
        return False
    return bool(torch.cuda.is_available())


def _run(argv: list[str], *, cwd: Path, timeout: int) -> dict[str, Any]:
    command = " ".join(argv)
    try:
        proc = subprocess.run(
            argv,
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {
            "command": command,
            "exit_code": None,
            "output": redact_local_paths(_strip_secrets(str(exc))),
        }
    output = redact_local_paths(_strip_secrets(proc.stdout + proc.stderr))
    return {"command": command, "exit_code": proc.returncode, "output": output}


def _strip_secrets(text: str) -> str:
    kept: list[str] = []
    for line in text.splitlines(keepends=True):
        upper = line.upper()
        if any(marker in upper and "=" in line for marker in _SECRET_MARKERS):
            kept.append("[redacted]\n")
            continue
        kept.append(line)
    return "".join(kept)


if __name__ == "__main__":
    raise SystemExit(main())
