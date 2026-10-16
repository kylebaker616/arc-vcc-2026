"""Pod allocation visible inside the guest. Does not call RunPod or read secrets."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any
from urllib.parse import unquote

_PUBLIC_ENV = (
    "RUNPOD_DC_ID",
    "RUNPOD_POD_ID",
    "RUNPOD_VOLUME_ID",
    "RUNPOD_GPU_NAME",
    "RUNPOD_GPU_COUNT",
    "RUNPOD_CPU_COUNT",
    "RUNPOD_MEM_GB",
)
_RAM_FLOOR_BYTES = 64 * 1024**3
_VCPU_FLOOR = 8


def observe_allocation() -> dict[str, Any]:
    """Record cgroup limits and the network mount. Host /proc totals are not the quota."""

    cpu_quota = _cpu_quota_cores()
    memory_max = _cgroup_int("memory.max")
    memory_current = _cgroup_int("memory.current")
    container = _mount("/")
    persistent = _mount("/workspace")
    distinct = None
    if container is not None and persistent is not None:
        distinct = container["source"] != persistent["source"]
    cluster_df = bool(persistent and persistent["source"].startswith("mfs"))
    advertised_mem = _int_env("RUNPOD_MEM_GB")
    return {
        "pod_id": _text_env("RUNPOD_POD_ID"),
        "datacenter": _text_env("RUNPOD_DC_ID"),
        "volume_id": _text_env("RUNPOD_VOLUME_ID"),
        "volume_kind": _text_env("VCC_VOLUME_KIND"),
        "gpu_name": _gpu_name(),
        "gpu_count": _int_env("RUNPOD_GPU_COUNT"),
        "advertised_cpu_count": _int_env("RUNPOD_CPU_COUNT"),
        "advertised_mem_gb": advertised_mem,
        "cgroup_cpu_quota_cores": cpu_quota,
        "cgroup_memory_max_bytes": memory_max,
        "cgroup_memory_current_bytes": memory_current,
        "cgroup_memory_headroom_bytes": _headroom(memory_max, memory_current),
        "host_cpu_count_visible": os.cpu_count(),
        "host_counters_are_not_the_quota": True,
        "container_mount": container,
        "persistent_mount": persistent,
        "persistent_distinct_from_container": distinct,
        "persistent_df_is_shared_cluster": cluster_df,
        "purchased_volume_gb_visible": False,
        "meets_ram_floor": memory_max is not None and memory_max >= _RAM_FLOOR_BYTES,
        "meets_vcpu_floor": cpu_quota is not None and cpu_quota >= _VCPU_FLOOR,
        "checkout_rate_visible_in_guest": False,
        "secrets_read": False,
    }


def _cpu_quota_cores() -> float | None:
    path = Path("/sys/fs/cgroup/cpu.max")
    if not path.exists():
        return None
    parts = path.read_text(encoding="utf-8").split()
    if len(parts) != 2 or parts[0] == "max" or not parts[0].isdigit() or not parts[1].isdigit():
        return None
    period = int(parts[1])
    if period <= 0:
        return None
    return round(int(parts[0]) / period, 2)


def _cgroup_int(name: str) -> int | None:
    path = Path("/sys/fs/cgroup") / name
    if not path.exists():
        return None
    text = path.read_text(encoding="utf-8").strip()
    if not text.isdigit():
        return None
    return int(text)


def _headroom(limit: int | None, used: int | None) -> int | None:
    if limit is None or used is None:
        return None
    return max(limit - used, 0)


def _mount(target: str) -> dict[str, str] | None:
    mounts = Path("/proc/mounts")
    if not mounts.exists():
        return None
    for line in mounts.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) < 3 or parts[1] != target:
            continue
        source = parts[0].replace("\\040", " ").replace("\\043", "#")
        return {"source": source, "fstype": parts[2]}
    return None


def _gpu_name() -> str | None:
    raw = _text_env("RUNPOD_GPU_NAME")
    if raw is None:
        return None
    return unquote(raw.replace("+", " "))


def _text_env(name: str) -> str | None:
    if name not in _PUBLIC_ENV and name != "VCC_VOLUME_KIND":
        return None
    value = os.environ.get(name)
    if value is None or not value.strip():
        return None
    return value.strip()


def _int_env(name: str) -> int | None:
    raw = _text_env(name)
    if raw is None or not raw.isdigit():
        return None
    return int(raw)
