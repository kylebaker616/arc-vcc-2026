"""Local memory guards. Official-sized matrices are estimated, not allocated."""

from __future__ import annotations

import resource
import subprocess
import sys
from typing import Any

from vcc26.io.challenge_contract import N_GENES, N_PREDICTED_CELLS
from vcc26.io.controls import LOCAL_RAM_LIMIT_BYTES

VCC_SAMPLE_GENES_PER_CELL = 300
VCC_SAMPLE_PEAK_FACTOR = 4


def peak_rss_bytes() -> int:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return int(rss)
    return int(rss) * 1024


def reclaimable_bytes() -> int | None:
    """Free plus inactive plus speculative pages. None when vm_stat is unavailable."""

    if sys.platform != "darwin":
        return None
    try:
        text = subprocess.check_output(["vm_stat"], text=True, timeout=10)
    except (OSError, subprocess.TimeoutExpired):
        return None
    page = 16384
    pages: dict[str, int] = {}
    for line in text.splitlines():
        if "page size of" in line:
            parts = line.split()
            page = int(parts[-2])
            continue
        if ":" not in line:
            continue
        key, raw = line.split(":", 1)
        number = raw.strip().strip(".")
        if number.isdigit():
            pages[key.strip()] = int(number)
    needed = ("Pages free", "Pages inactive", "Pages speculative")
    if any(name not in pages for name in needed):
        return None
    return sum(pages[name] for name in needed) * page


def fixture_density_estimate(
    *,
    nnz: int,
    n_cells: int,
    n_genes: int,
    ram_limit_bytes: int = LOCAL_RAM_LIMIT_BYTES,
) -> dict[str, Any]:
    if n_cells < 1 or n_genes < 1 or nnz < 0:
        raise ValueError("fixture density inputs must be nonnegative with a positive shape")
    denominator = n_cells * n_genes
    numerator = nnz * N_PREDICTED_CELLS * N_GENES
    density = nnz / denominator
    estimated_nnz = (numerator + denominator - 1) // denominator
    sparse_bytes = estimated_nnz * 8 + (N_PREDICTED_CELLS + 1) * 8
    dense_bytes = N_PREDICTED_CELLS * N_GENES * 8
    exceeds = sparse_bytes >= ram_limit_bytes or dense_bytes >= ram_limit_bytes
    warning = None
    if exceeds:
        warning = (
            "estimated official matrix at the measured fixture density exceeds "
            "the local RAM limit and was not allocated"
        )
    return {
        "fixture_nnz": int(nnz),
        "fixture_cells": int(n_cells),
        "fixture_genes": int(n_genes),
        "fixture_density": density,
        "official_cells_not_allocated": N_PREDICTED_CELLS,
        "official_genes": N_GENES,
        "estimated_official_nnz": estimated_nnz,
        "estimated_sparse_csr_bytes": sparse_bytes,
        "estimated_dense_float64_bytes": dense_bytes,
        "ram_limit_bytes": ram_limit_bytes,
        "allocated": False,
        "warning": warning,
    }


def vcc_sample_decision(
    *,
    available_bytes: int | None,
    ram_limit_bytes: int = LOCAL_RAM_LIMIT_BYTES,
) -> dict[str, Any]:
    """Decide whether `vcc sample --full` is allowed to allocate.

    The 8 GiB local profile never allows it. A larger limit still has to clear
    the conservative peak estimate against measured reclaimable memory.
    """

    nnz = N_PREDICTED_CELLS * VCC_SAMPLE_GENES_PER_CELL
    payload = nnz * 8 + (N_PREDICTED_CELLS + 1) * 8
    estimated_peak = payload * VCC_SAMPLE_PEAK_FACTOR
    reasons: list[str] = []
    if ram_limit_bytes <= LOCAL_RAM_LIMIT_BYTES:
        reasons.append(
            "local 8 GiB profile refuses a full 360,000-cell vcc sample"
        )
    if available_bytes is None:
        reasons.append("reclaimable memory was not measured")
    elif estimated_peak > available_bytes:
        reasons.append("conservative peak estimate exceeds measured reclaimable memory")
    if estimated_peak > ram_limit_bytes // 2:
        reasons.append("conservative peak estimate exceeds half of the RAM limit")
    return {
        "command": "vcc sample --full",
        "ran": False,
        "trained": False,
        "competitive": False,
        "claimed_as_submission": False,
        "memory_permits": not reasons,
        "reasons": reasons,
        "genes_per_cell": VCC_SAMPLE_GENES_PER_CELL,
        "cells": N_PREDICTED_CELLS,
        "nnz": nnz,
        "payload_bytes": payload,
        "peak_factor": VCC_SAMPLE_PEAK_FACTOR,
        "peak_factor_basis": (
            "unmeasured generator overhead; four times the CSR payload "
            "is the local refusal threshold"
        ),
        "estimated_peak_bytes": estimated_peak,
        "available_bytes": available_bytes,
        "ram_limit_bytes": ram_limit_bytes,
    }
