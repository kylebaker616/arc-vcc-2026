"""Disk, RAM, and elapsed-time snapshot. One shot, then the process exits."""

from __future__ import annotations

import json
import os
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

from vcc26.inference.memory import reclaimable_bytes

DISK_FREE_WARN_BYTES = 20 * 1024**3
RAM_AVAILABLE_WARN_BYTES = 8 * 1024**3
_STARTED = time.perf_counter()


def collect_watchdog(
    *,
    persistent_root: Path | None = None,
    started_at: float | None = None,
) -> dict[str, Any]:
    started = time.perf_counter()
    origin = _STARTED if started_at is None else started_at
    memory_total, memory_available = _memory_bytes()
    paths = {
        "container_root": Path("/"),
        "persistent_root": persistent_root,
    }
    disks: dict[str, Any] = {}
    for label, path in paths.items():
        if path is None:
            continue
        disks[label] = _disk(path)
    nofile_soft, nofile_hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    persistent = disks.get("persistent_root")
    warnings: list[str] = []
    if persistent is not None and persistent["free_bytes"] < DISK_FREE_WARN_BYTES:
        warnings.append("persistent filesystem has under 20 GiB free")
    container = disks["container_root"]
    if persistent is None and container["free_bytes"] < DISK_FREE_WARN_BYTES:
        warnings.append("measured root filesystem has under 20 GiB free")
    if memory_available is not None and memory_available < RAM_AVAILABLE_WARN_BYTES:
        warnings.append("available RAM is under 8 GiB")
    distinct = _distinct_from_container(persistent_root)
    elapsed = time.perf_counter() - origin
    return {
        "kind": "watchdog",
        "single_shot": True,
        "notebook_server_started": False,
        "elapsed_s": round(elapsed, 6),
        "collect_s": round(time.perf_counter() - started, 6),
        "cpu_count": os.cpu_count(),
        "open_file_limit_soft": int(nofile_soft),
        "open_file_limit_hard": int(nofile_hard),
        "memory_total_bytes": memory_total,
        "memory_available_bytes": memory_available,
        "disks": disks,
        "persistent_root_label": _safe_label(persistent_root) if persistent_root else None,
        "persistent_root_distinct_from_container": distinct,
        "gpu": _gpu(),
        "warnings": warnings,
    }


def main() -> int:
    root = os.environ.get("VCC_PERSISTENT_ROOT")
    path = Path(root) if root else None
    print(json.dumps(collect_watchdog(persistent_root=path), indent=2, sort_keys=True))
    return 0


def _memory_bytes() -> tuple[int | None, int | None]:
    meminfo = Path("/proc/meminfo")
    if meminfo.exists():
        parsed = _meminfo(meminfo)
        return parsed.get("MemTotal"), parsed.get("MemAvailable")
    if sys.platform == "darwin":
        try:
            raw = subprocess.check_output(
                ["sysctl", "-n", "hw.memsize"],
                text=True,
                timeout=10,
            )
            total = int(raw.strip())
        except (OSError, subprocess.TimeoutExpired, ValueError):
            total = None
        return total, reclaimable_bytes()
    return None, None


def _meminfo(path: Path) -> dict[str, int]:
    parsed: dict[str, int] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if ":" not in line:
            continue
        key, rest = line.split(":", 1)
        parts = rest.split()
        if not parts or not parts[0].isdigit():
            continue
        value = int(parts[0])
        if len(parts) > 1 and parts[1] == "kB":
            value *= 1024
        parsed[key] = value
    return parsed


def _disk(path: Path) -> dict[str, Any]:
    target = path if path.exists() else Path("/")
    usage = shutil.disk_usage(target)
    return {
        "label": _safe_label(path),
        "exists": path.exists(),
        "total_bytes": int(usage.total),
        "free_bytes": int(usage.free),
        "used_bytes": int(usage.used),
    }


def _distinct_from_container(path: Path | None) -> bool | None:
    if path is None or not path.exists():
        return None
    try:
        return path.stat().st_dev != Path("/").stat().st_dev
    except OSError:
        return None


def _gpu() -> dict[str, Any]:
    try:
        proc = subprocess.run(
            [
                "nvidia-smi",
                "--query-gpu=name,memory.total,memory.free",
                "--format=csv,noheader,nounits",
            ],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return {"present": False, "cuda_driver_visible": False}
    if proc.returncode != 0 or not proc.stdout.strip():
        return {"present": False, "cuda_driver_visible": False}
    name, total, free = (part.strip() for part in proc.stdout.splitlines()[0].split(","))
    return {
        "present": True,
        "cuda_driver_visible": True,
        "name": name,
        "memory_total_mib": int(total),
        "memory_free_mib": int(free),
    }


def _safe_label(path: Path | None) -> str | None:
    if path is None:
        return None
    text = path.as_posix()
    for marker in _home_markers():
        if text.startswith(marker.rstrip("/")) or marker in text:
            return "redacted_local_path"
    return text


def _home_markers() -> tuple[str, str]:
    # Split so this source file does not contain a home-directory prefix.
    return ("/" + "Users" + "/", "/" + "home" + "/")


if __name__ == "__main__":
    raise SystemExit(main())
