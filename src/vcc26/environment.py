"""Runtime fingerprint of the interpreter that actually executes the package."""

from __future__ import annotations

import os
import platform

LOCAL_THREAD_CAPS: dict[str, str] = {
    "OPENBLAS_NUM_THREADS": "2",
    "OMP_NUM_THREADS": "2",
    "MALLOC_ARENA_MAX": "2",
}


def apply_local_thread_caps() -> dict[str, str]:
    """Cap BLAS and allocator threads on the 8 GB workstation.

    Existing values are left in place. A later RunPod shell can export a
    larger cap before the process starts.
    """

    applied: dict[str, str] = {}
    for key, value in LOCAL_THREAD_CAPS.items():
        os.environ.setdefault(key, value)
        applied[key] = os.environ[key]
    return applied


def fingerprint() -> dict[str, str]:
    mac = platform.mac_ver()[0]
    return {
        "python": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "os": platform.system(),
        "os_release": platform.release(),
        "os_version": mac or platform.version(),
        "arch": platform.machine(),
        "platform": platform.platform(),
    }
