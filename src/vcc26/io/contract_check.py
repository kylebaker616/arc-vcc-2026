"""Metadata check of the official gene and target panel.

This module reads the C01 manifest and, when a bundle is passed, the panel
CSV files. It does not open control H5AD files and it does not construct the
360,000 predicted cells.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from vcc26.errors import ContractError, InspectError
from vcc26.io.challenge_contract import (
    CELLS_PER_TARGET,
    N_CONTEXTS,
    N_GENES,
    N_PREDICTED_CELLS,
    N_TARGETS,
    context_labels,
)
from vcc26.io.controls import (
    _GENE_HEADERS,
    LOCAL_RAM_LIMIT_BYTES,
    _read_symbols,
    _sha256,
    _symbol_hash,
)

_PANEL_FILES = ("manifest.json", "gene_names.csv", "pert_counts.csv")
_MATRIX_SUFFIXES = (".h5ad", ".zip")


def validate_contract(
    *,
    source_manifest: Path,
    bundle: Path | None = None,
    ram_limit_bytes: int = LOCAL_RAM_LIMIT_BYTES,
) -> dict[str, Any]:
    recorded = json.loads(source_manifest.read_text(encoding="utf-8"))
    issues: list[str] = []
    contexts = tuple(recorded.get("contexts", ()))
    n_genes = recorded.get("n_genes")
    n_targets = recorded.get("n_targets")
    cells_per_pert = recorded.get("cells_per_pert")
    if n_genes != N_GENES:
        issues.append(f"C01 manifest n_genes is {n_genes}, official axis is {N_GENES}")
    if n_targets != N_TARGETS:
        issues.append(f"C01 manifest n_targets is {n_targets}, official panel is {N_TARGETS}")
    if len(contexts) != N_CONTEXTS:
        issues.append(
            f"C01 manifest has {len(contexts)} contexts, official phases have {N_CONTEXTS}"
        )
    if cells_per_pert != CELLS_PER_TARGET:
        issues.append(
            f"C01 manifest cells_per_pert is {cells_per_pert}, official count is {CELLS_PER_TARGET}"
        )
    try:
        manifest_order = context_labels({"contexts": list(contexts)})
    except ContractError as exc:
        issues.append(f"context labels could not be read from the phase manifest: {exc}")
        manifest_order = tuple(contexts)
    else:
        if manifest_order != contexts:
            issues.append("context order drifted away from the phase manifest")
    official_cells = 0
    if all(isinstance(value, int) for value in (n_targets, cells_per_pert)) and contexts:
        official_cells = int(n_targets) * len(contexts) * int(cells_per_pert)
    if official_cells != N_PREDICTED_CELLS:
        issues.append(
            f"official cell count metadata is {official_cells}, expected {N_PREDICTED_CELLS}"
        )
    bundle_manifest = recorded.get("bundle_manifest")
    if isinstance(bundle_manifest, dict) and tuple(bundle_manifest.get("contexts", ())) != contexts:
        issues.append("bundle manifest context order does not match the C01 source manifest")
    live: dict[str, Any] | None = None
    if bundle is not None:
        live = inspect_panel_metadata(bundle, recorded)
        issues.extend(live["issues"])
    constructed = 0
    dense_bytes = N_PREDICTED_CELLS * N_GENES * 8
    warning = (
        "validate-contract does not construct the 360,000 model cells; "
        "a dense float64 matrix of that shape exceeds the local RAM limit"
    )
    return {
        "step": "C02",
        "kind": "official_contract_metadata",
        "status": "pass" if not issues else "fail",
        "issues": issues,
        "source_manifest": "data/manifests/validation.json",
        "context_labels": list(manifest_order),
        "context_order_source": "phase_manifest",
        "n_genes": n_genes,
        "n_targets": n_targets,
        "cells_per_pert": cells_per_pert,
        "official_cell_count_metadata": official_cells,
        "model_cells_constructed": constructed,
        "h5ad_opened": False if live is None else live["h5ad_opened"],
        "h5ad_bytes_read": 0 if live is None else live["h5ad_bytes_read"],
        "live_bundle_checked": live is not None,
        "live_panel": None if live is None else live["panel"],
        "memory": {
            "estimated_dense_float64_bytes": dense_bytes,
            "ram_limit_bytes": ram_limit_bytes,
            "exceeds_local_ram": dense_bytes > ram_limit_bytes,
            "allocated": False,
            "warning": warning,
        },
        "official_raw_data_modified": False,
        "scores_computed": False,
    }


def inspect_panel_metadata(bundle: Path, recorded: dict[str, Any]) -> dict[str, Any]:
    """Hash the panel CSV files and stat matrix files. H5AD contents stay unread."""

    issues: list[str] = []
    panel: dict[str, Any] = {}
    provenance = recorded.get("hash_provenance")
    if not isinstance(provenance, dict):
        issues.append("C01 manifest has no hash provenance")
        provenance = {}
    bundle_manifest_path = bundle / "manifest.json"
    try:
        bundle_manifest = json.loads(bundle_manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        issues.append(f"bundle manifest.json could not be read: {exc.__class__.__name__}")
        bundle_manifest = {}
    if tuple(bundle_manifest.get("contexts", ())) != tuple(recorded.get("contexts", ())):
        issues.append("live bundle context order does not match the C01 manifest")
    try:
        genes = _read_symbols(
            bundle / "gene_names.csv",
            manifest_count=int(bundle_manifest["n_genes"]),
            header_names=set(_GENE_HEADERS),
        )
        panel["n_genes"] = len(genes)
        panel["gene_order_sha256"] = _symbol_hash(genes)
        if panel["gene_order_sha256"] != recorded.get("gene_order_sha256"):
            issues.append("live gene order hash does not match the C01 manifest")
    except (InspectError, KeyError, TypeError, ValueError) as exc:
        issues.append(f"gene panel check failed: {exc}")
    pert_col = str(bundle_manifest.get("pert_col", "target_gene"))
    try:
        targets = _read_symbols(
            bundle / "pert_counts.csv",
            manifest_count=int(bundle_manifest["n_constructs"]),
            header_names={pert_col, "target_gene", "perturbation"},
        )
        panel["n_targets"] = len(targets)
        panel["target_order_sha256"] = _symbol_hash(targets)
        if panel["target_order_sha256"] != recorded.get("target_order_sha256"):
            issues.append("live target order hash does not match the C01 manifest")
    except (InspectError, KeyError, TypeError, ValueError) as exc:
        issues.append(f"target panel check failed: {exc}")
    file_checks: list[dict[str, Any]] = []
    for name, meta in provenance.items():
        path = bundle / name
        record: dict[str, Any] = {"name": name, "present": path.is_file()}
        if not path.is_file():
            issues.append(f"bundle is missing {name}")
            file_checks.append(record)
            continue
        size = path.stat().st_size
        record["bytes"] = size
        record["bytes_match_c01"] = size == meta.get("bytes")
        if not record["bytes_match_c01"]:
            issues.append(f"{name} byte size does not match the C01 manifest")
        matrix_file = name.endswith(_MATRIX_SUFFIXES) or name.startswith("context_")
        if matrix_file and name.endswith((".h5ad", ".zip")):
            record["opened"] = False
            record["sha256_recomputed"] = False
        elif name in _PANEL_FILES or name.endswith(".csv") or name.endswith(".json"):
            digest = _sha256(path)
            record["sha256"] = digest
            record["sha256_match_c01"] = digest == meta.get("sha256")
            record["opened_as_matrix"] = False
            if not record["sha256_match_c01"]:
                issues.append(f"{name} sha256 does not match the C01 manifest")
        file_checks.append(record)
    panel["files"] = file_checks
    return {
        "issues": issues,
        "panel": panel,
        "h5ad_opened": False,
        "h5ad_bytes_read": 0,
    }
