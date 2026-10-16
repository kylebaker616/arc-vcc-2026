"""Inspect official control bundles without densifying an H5AD.

Cell matrices stay on disk. AnnData opens each file with ``backed='r'`` and
reads a handful of CSR rows. Library-size and detected-gene quantiles are
computed by streaming CSR ``data`` chunks through h5py. A chunk is refused
before it is read when its byte span exceeds the cap.
"""

from __future__ import annotations

import hashlib
import json
import math
import resource
import shutil
import sys
import time
import zipfile
from collections.abc import Callable, Iterator, Mapping, Sequence
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
from scipy import sparse

from vcc26.environment import apply_local_thread_caps
from vcc26.errors import InspectError
from vcc26.io.challenge_contract import context_labels
from vcc26.io.phase import infer_stage, phase_switch_plan, source_root_alias

LOCAL_RAM_LIMIT_BYTES = 8 * 1024**3
MAX_CHUNK_BYTES = 8 * 1024**2
DEFAULT_SAMPLE_CELLS = 64
DEFAULT_CHUNK_ROWS = 128
_QUANTILES = (0.0, 0.25, 0.5, 0.75, 1.0)
_MANIFEST_KEYS = (
    "season",
    "partition",
    "panel_id",
    "contexts",
    "pert_col",
    "context_col",
    "control_label",
    "n_genes",
    "n_constructs",
    "per_context",
    "cells_per_pert",
)
_PER_CONTEXT_KEYS = (
    "n_perturbations",
    "control_cells",
    "ground_truth_cells",
    "n_ntc_ids",
)
_GENE_HEADERS = frozenset({"gene_name", "gene", "genes"})
_ARCHIVE_NAME = "vcc_2026_controls.zip"
_NTC_COLUMN = "ntc_id"


def inspect_controls(
    bundle: Path,
    *,
    sample_cells: int = DEFAULT_SAMPLE_CELLS,
    chunk_rows: int = DEFAULT_CHUNK_ROWS,
    ram_limit_bytes: int = LOCAL_RAM_LIMIT_BYTES,
    progress: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Validate one local control bundle and summarize it.

    ``bundle`` is a directory of extracted files or a flat ``.zip`` archive.
    Paths in the returned document are aliases such as ``${VCC_DATA_ROOT}``.
    """

    apply_local_thread_caps()
    if sample_cells < 1:
        raise InspectError("sample_cells must be positive")
    if chunk_rows < 1:
        raise InspectError("chunk_rows must be positive")
    started = time.perf_counter()
    say = progress or (lambda _message: None)
    root, archive_meta, cleanup = _open_bundle(bundle, say)
    try:
        manifest_path = root / "manifest.json"
        manifest = _load_manifest(manifest_path)
        stage, partition_conflict = infer_stage(manifest)
        labels = context_labels(manifest)
        alias_root = source_root_alias(stage)
        expected = _expected_names(labels)
        say("hashing bundle files")
        present = _present_files(root)
        missing = [name for name in expected if name not in present]
        if missing:
            raise InspectError("bundle is missing " + ", ".join(missing))
        zipped_members = archive_meta.get("members")
        if archive_meta.get("kind") == "zip" and set(zipped_members or []) != expected:
            raise InspectError("archive members do not match the manifest file set")
        unexpected = sorted(
            name
            for name in present
            if name not in expected and name != _ARCHIVE_NAME and not name.startswith(".")
        )
        files = [
            _file_record(root / name, alias_root, _role(name)) for name in _record_order(labels)
        ]
        archive = _archive_record(
            root,
            alias_root,
            expected,
            archive_meta,
            member_order=_record_order(labels),
            files_by_name={row["name"]: row for row in files},
        )
        if archive.get("zip_present"):
            files.append(
                {
                    "name": _ARCHIVE_NAME,
                    "alias": archive["alias"],
                    "sha256": archive["sha256"],
                    "bytes": archive["bytes"],
                    "role": "archive",
                }
            )
        elif archive_meta.get("container_sha256"):
            files.append(
                {
                    "name": archive_meta["container_name"],
                    "alias": f"{alias_root}/{archive_meta['container_name']}",
                    "sha256": archive_meta["container_sha256"],
                    "bytes": archive_meta["container_bytes"],
                    "role": "archive",
                }
            )
        genes = _read_symbols(
            root / "gene_names.csv",
            manifest_count=_as_int(manifest["n_genes"], "n_genes"),
            header_names=_GENE_HEADERS,
        )
        pert_col = _as_text(manifest["pert_col"], "pert_col")
        targets = _read_symbols(
            root / "pert_counts.csv",
            manifest_count=_as_int(manifest["n_constructs"], "n_constructs"),
            header_names={pert_col, "target_gene", "perturbation"},
        )
        warnings: list[dict[str, Any]] = []
        if partition_conflict:
            warnings.append(
                {
                    "code": "phase_partition_conflicts_with_contexts",
                    "message": "manifest partition and context set name different phases",
                }
            )
        if unexpected:
            warnings.append(
                {
                    "code": "unexpected_bundle_file",
                    "message": "bundle contains files outside the control archive set",
                    "names": unexpected,
                }
            )
        duplicate_genes = _duplicate_symbols(genes)
        if duplicate_genes:
            warnings.append(
                {
                    "code": "duplicate_genes",
                    "message": "gene_names.csv repeats symbols",
                    "symbols": duplicate_genes[:20],
                    "count": len(duplicate_genes),
                }
            )
        duplicate_targets = _duplicate_symbols(targets)
        if duplicate_targets:
            warnings.append(
                {
                    "code": "duplicate_targets",
                    "message": "pert_counts.csv repeats target symbols",
                    "symbols": duplicate_targets[:20],
                    "count": len(duplicate_targets),
                }
            )
        contexts: list[dict[str, Any]] = []
        max_chunk_bytes = 0
        hashed = {row["name"]: row for row in files}
        for label in labels:
            say(f"reading context {label}")
            name = f"context_{label}.h5ad"
            summary, chunk_bytes = _inspect_context(
                root / name,
                label=label,
                manifest=manifest,
                genes=genes,
                alias_root=alias_root,
                sample_cells=sample_cells,
                chunk_rows=chunk_rows,
                warnings=warnings,
                file_sha=hashed[name]["sha256"],
                file_bytes=hashed[name]["bytes"],
            )
            max_chunk_bytes = max(max_chunk_bytes, chunk_bytes)
            contexts.append(summary)
        peak = _peak_rss_bytes()
        limits_respected = (
            peak < ram_limit_bytes and max_chunk_bytes <= MAX_CHUNK_BYTES
        )
        status = "pass" if not warnings else "pass_with_warnings"
        if not limits_respected:
            status = "fail"
        report: dict[str, Any] = {
            "step": "C01",
            "status": status,
            "stage": stage,
            "source_root_alias": alias_root,
            "season": manifest["season"],
            "partition": manifest["partition"],
            "panel_id": manifest["panel_id"],
            "context_labels": list(labels),
            "context_label_source": "phase_manifest",
            "n_genes": len(genes),
            "target_count": len(targets),
            "target_order_head": targets[:8],
            "target_order_sha256": _symbol_hash(targets),
            "cells_per_pert": _as_int(manifest["cells_per_pert"], "cells_per_pert"),
            "control_label": _as_text(manifest["control_label"], "control_label"),
            "gene_order_sha256": _symbol_hash(genes),
            "gene_order_head": genes[:8],
            "gene_order_tail": genes[-4:],
            "gene_id_alignment": all(row["gene_ids_aligned"] for row in contexts),
            "duplicate_gene_count": len(duplicate_genes),
            "ground_truth_loaded": False,
            "files": files,
            "archive": archive,
            "contexts": contexts,
            "warnings": warnings,
            "read_mode": {
                "anndata_backed": "r",
                "csr_chunks": True,
                "densified_full_matrix": False,
                "sample_cells": sample_cells,
                "chunk_rows": chunk_rows,
                "max_chunk_bytes": MAX_CHUNK_BYTES,
                "max_chunk_bytes_seen": max_chunk_bytes,
            },
            "memory": {
                "ram_limit_bytes": ram_limit_bytes,
                "peak_rss_bytes": peak,
                "limits_respected": limits_respected,
                "platform_rss": "ru_maxrss",
            },
            "duration_s": round(time.perf_counter() - started, 3),
            "phase_switch": phase_switch_plan(stage),
            "manifest": manifest,
        }
        return report
    finally:
        cleanup()


def build_source_manifest(report: Mapping[str, Any]) -> dict[str, Any]:
    """Provenance document. Paths are aliases, not machine-local directories."""

    files = list(report["files"])
    return {
        "stage": report["stage"],
        "season": report["season"],
        "partition": report["partition"],
        "panel_id": report["panel_id"],
        "source_root_alias": report["source_root_alias"],
        "sources": files,
        "hash_provenance": {
            row["name"]: {
                "sha256": row["sha256"],
                "bytes": row["bytes"],
                "alias": row["alias"],
            }
            for row in files
        },
        "contexts": list(report["context_labels"]),
        "context_source": "phase_manifest",
        "n_genes": report["n_genes"],
        "gene_order_sha256": report["gene_order_sha256"],
        "n_targets": report["target_count"],
        "target_panel_source": "pert_counts.csv",
        "target_order_sha256": report["target_order_sha256"],
        "cells_per_pert": report["cells_per_pert"],
        "control_label": report["control_label"],
        "ground_truth_loaded": False,
        "contains_cell_matrix": False,
        "phase_switch": report["phase_switch"],
        "bundle_manifest": report["manifest"],
    }


def build_control_stats_cache(report: Mapping[str, Any]) -> dict[str, Any]:
    """Quantiles and hashes only. This is not a copy of the control matrices."""

    return {
        "format": "vcc26.control_stats.v1",
        "stage": report["stage"],
        "source_root_alias": report["source_root_alias"],
        "panel_id": report["panel_id"],
        "context_labels": list(report["context_labels"]),
        "n_genes": report["n_genes"],
        "target_count": report["target_count"],
        "gene_order_sha256": report["gene_order_sha256"],
        "file_sha256": {row["name"]: row["sha256"] for row in report["files"]},
        "contexts": [
            {
                "context": ctx["context"],
                "n_obs": ctx["n_obs"],
                "n_vars": ctx["n_vars"],
                "nnz": ctx["nnz"],
                "sparsity": ctx["sparsity"],
                "sample_sparsity": ctx["sample_sparsity"],
                "sample_cells": ctx["sample_cells"],
                "library_size_quantiles": ctx["library_size_quantiles"],
                "detected_gene_quantiles": ctx["detected_gene_quantiles"],
                "counts_are_integers": ctx["counts_are_integers"],
                "stored_dtype": ctx["stored_dtype"],
                "gene_ids_aligned": ctx["gene_ids_aligned"],
                "context_labels_observed": ctx["context_labels_observed"],
                "sha256": ctx["sha256"],
            }
            for ctx in report["contexts"]
        ],
        "warnings": list(report["warnings"]),
        "memory_limits_respected": report["memory"]["limits_respected"],
        "densified_full_matrix": False,
        "contains_expression_matrix": False,
    }


def _home_markers() -> tuple[str, str]:
    # Split so this source file does not itself contain a home-directory prefix.
    return ("/" + "Users" + "/", "/" + "home" + "/")


def write_public_json(path: Path, payload: Mapping[str, Any]) -> None:
    text = json.dumps(payload, indent=2) + "\n"
    if any(marker in text for marker in _home_markers()):
        raise InspectError("refusing to write a home-directory path into an artifact")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _inspect_context(
    path: Path,
    *,
    label: str,
    manifest: Mapping[str, Any],
    genes: Sequence[str],
    alias_root: str,
    sample_cells: int,
    chunk_rows: int,
    warnings: list[dict[str, Any]],
    file_sha: str,
    file_bytes: int,
) -> tuple[dict[str, Any], int]:
    per_context = manifest["per_context"]
    if not isinstance(per_context, Mapping) or label not in per_context:
        raise InspectError(f"manifest per_context is missing {label}")
    block = per_context[label]
    if not isinstance(block, Mapping):
        raise InspectError(f"manifest per_context.{label} must be a mapping")
    for key in _PER_CONTEXT_KEYS:
        if key not in block:
            raise InspectError(f"manifest per_context.{label} is missing {key}")
    scan = _scan_csr(path, chunk_rows=chunk_rows)
    expected_cells = _as_int(block["control_cells"], f"per_context.{label}.control_cells")
    expected_genes = _as_int(manifest["n_genes"], "n_genes")
    if scan["n_obs"] != expected_cells:
        raise InspectError(
            f"context {label} has {scan['n_obs']} cells, manifest lists {expected_cells}"
        )
    if scan["n_vars"] != expected_genes:
        raise InspectError(
            f"context {label} has {scan['n_vars']} genes, manifest lists {expected_genes}"
        )
    if _as_int(block["n_perturbations"], f"per_context.{label}.n_perturbations") != _as_int(
        manifest["n_constructs"], "n_constructs"
    ):
        raise InspectError(f"context {label} n_perturbations does not match n_constructs")
    _as_int(block["ground_truth_cells"], f"per_context.{label}.ground_truth_cells")
    sample = _sample_backed(
        path,
        n_obs=scan["n_obs"],
        n_vars=scan["n_vars"],
        sample_cells=sample_cells,
        context_col=_as_text(manifest["context_col"], "context_col"),
        pert_col=_as_text(manifest["pert_col"], "pert_col"),
    )
    if sample["var_names"] != list(genes):
        aligned = False
        mismatch = _first_mismatch(sample["var_names"], genes)
        warnings.append(
            {
                "code": "gene_id_misaligned",
                "context": label,
                "message": "var index does not match gene_names.csv",
                "first_mismatch_index": mismatch,
            }
        )
    else:
        aligned = True
    var_dups = _duplicate_symbols(sample["var_names"])
    if var_dups:
        warnings.append(
            {
                "code": "duplicate_genes",
                "context": label,
                "message": "H5AD var index repeats symbols",
                "symbols": var_dups[:20],
                "count": len(var_dups),
            }
        )
    observed_contexts = sample["context_labels"]
    if observed_contexts != [label]:
        warnings.append(
            {
                "code": "context_metadata_differs_from_manifest",
                "context": label,
                "message": "obs context labels differ from the archive manifest",
                "expected": label,
                "observed": observed_contexts,
            }
        )
    if not scan["counts_are_integers"]:
        warnings.append(
            {
                "code": "raw_counts_not_integers",
                "context": label,
                "message": "stored counts include a fractional, negative, or non-finite value",
                "reason": scan["count_problem"],
                "first_row": scan["first_bad_row"],
            }
        )
    control_label = _as_text(manifest["control_label"], "control_label")
    if sample["target_labels"] != [control_label]:
        warnings.append(
            {
                "code": "control_label_differs",
                "context": label,
                "message": "obs target labels differ from the manifest control label",
                "expected": control_label,
                "observed": sample["target_labels"],
            }
        )
    expected_ntc = _as_int(block["n_ntc_ids"], f"per_context.{label}.n_ntc_ids")
    if sample["n_ntc_ids"] != expected_ntc:
        warnings.append(
            {
                "code": "ntc_id_count_differs",
                "context": label,
                "message": "obs ntc_id cardinality differs from the manifest",
                "expected": expected_ntc,
                "observed": sample["n_ntc_ids"],
            }
        )
    denom = scan["n_obs"] * scan["n_vars"]
    sparsity = 1.0 if denom == 0 else 1.0 - (scan["nnz"] / denom)
    summary = {
        "context": label,
        "alias": f"{alias_root}/context_{label}.h5ad",
        "sha256": file_sha,
        "bytes": file_bytes,
        "n_obs": scan["n_obs"],
        "n_vars": scan["n_vars"],
        "nnz": scan["nnz"],
        "stored_dtype": scan["stored_dtype"],
        "encoding": "csr_matrix",
        "sparsity": _num(sparsity),
        "sample_cells": sample["sample_cells"],
        "sample_nnz": sample["sample_nnz"],
        "sample_sparsity": _num(sample["sample_sparsity"]),
        "library_size_quantiles": scan["library_size_quantiles"],
        "detected_gene_quantiles": scan["detected_gene_quantiles"],
        "sample_library_size_quantiles": sample["library_size_quantiles"],
        "counts_are_integers": scan["counts_are_integers"],
        "gene_ids_aligned": aligned,
        "context_labels_observed": observed_contexts,
        "target_labels_observed": sample["target_labels"],
        "n_ntc_ids_observed": sample["n_ntc_ids"],
        "obs_columns": sample["obs_columns"],
        "backed": True,
    }
    return summary, scan["max_chunk_bytes"]


def _scan_csr(path: Path, *, chunk_rows: int) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        if "X" not in handle:
            raise InspectError(f"{path.name} has no X")
        encoding = _attr_text(handle["X"].attrs.get("encoding-type"))
        if encoding != "csr_matrix":
            raise InspectError(f"{path.name} X encoding is {encoding}, expected csr_matrix")
        indptr = np.asarray(handle["X/indptr"][:], dtype=np.int64)
        if indptr.ndim != 1 or indptr.size < 2:
            raise InspectError(f"{path.name} CSR indptr is missing")
        if int(indptr[0]) != 0 or np.any(np.diff(indptr) < 0):
            raise InspectError(f"{path.name} CSR indptr is not monotonic")
        shape = handle["X"].attrs.get("shape")
        if shape is None or len(shape) != 2:
            raise InspectError(f"{path.name} CSR shape is missing")
        n_obs = int(indptr.size - 1)
        n_vars = int(shape[1])
        if int(shape[0]) != n_obs:
            raise InspectError(f"{path.name} CSR shape does not match indptr")
        data = handle["X/data"]
        nnz = int(indptr[-1])
        if int(data.shape[0]) != nnz or int(handle["X/indices"].shape[0]) != nnz:
            raise InspectError(f"{path.name} CSR data and indices do not match indptr")
        itemsize = int(data.dtype.itemsize)
        max_values = max(1, MAX_CHUNK_BYTES // itemsize)
        library = np.zeros(n_obs, dtype=np.float64)
        detected = np.diff(indptr)
        counts_ok = True
        count_problem: str | None = None
        first_bad: int | None = None
        max_chunk_bytes = 0
        for start, end in _row_batches(indptr, max_rows=chunk_rows, max_values=max_values):
            span = int(indptr[end] - indptr[start])
            estimated = span * itemsize
            if estimated > MAX_CHUNK_BYTES:
                raise InspectError(
                    f"{path.name} CSR chunk would exceed {MAX_CHUNK_BYTES} bytes; not reading it"
                )
            chunk = np.asarray(data[int(indptr[start]) : int(indptr[end])])
            max_chunk_bytes = max(max_chunk_bytes, int(chunk.nbytes))
            if chunk.size and counts_ok:
                problem = _count_problem(chunk)
                if problem is not None:
                    counts_ok = False
                    count_problem = problem
                    first_bad = start
            local = indptr[start : end + 1] - indptr[start]
            library[start:end] = _row_sums(chunk, local)
        stored_dtype = str(data.dtype)
    return {
        "n_obs": n_obs,
        "n_vars": n_vars,
        "nnz": nnz,
        "stored_dtype": stored_dtype,
        "counts_are_integers": counts_ok,
        "count_problem": count_problem,
        "first_bad_row": first_bad,
        "library_size_quantiles": _quantiles(library),
        "detected_gene_quantiles": _quantiles(detected.astype(np.float64, copy=False)),
        "max_chunk_bytes": max_chunk_bytes,
    }


def _sample_backed(
    path: Path,
    *,
    n_obs: int,
    n_vars: int,
    sample_cells: int,
    context_col: str,
    pert_col: str,
) -> dict[str, Any]:
    adata = ad.read_h5ad(path, backed="r")
    try:
        if not bool(getattr(adata, "isbacked", False)):
            raise InspectError(f"{path.name} did not open in backed mode")
        matrix = adata.X
        if getattr(matrix, "format", None) != "csr":
            raise InspectError(f"{path.name} backed X is not CSR")
        if adata.n_obs != n_obs or adata.n_vars != n_vars:
            raise InspectError(f"{path.name} backed shape does not match the CSR header")
        positions = _sample_positions(n_obs, sample_cells)
        sample_nnz = 0
        libraries: list[float] = []
        for pos in positions:
            row = matrix[int(pos) : int(pos) + 1]
            if not sparse.isspmatrix_csr(row):
                raise InspectError(f"{path.name} backed row did not come back as CSR")
            if row.shape != (1, n_vars):
                raise InspectError(f"{path.name} backed row has shape {row.shape}")
            sample_nnz += int(row.nnz)
            libraries.append(float(row.data.sum()) if row.data.size else 0.0)
        obs_columns = [str(column) for column in adata.obs.columns]
        for column in (pert_col, context_col, _NTC_COLUMN):
            if column not in adata.obs.columns:
                raise InspectError(f"{path.name} obs is missing {column}")
        denom = len(positions) * n_vars
        sample_sparsity = 1.0 if denom == 0 else 1.0 - (sample_nnz / denom)
        return {
            "var_names": [str(gene) for gene in adata.var_names],
            "context_labels": _used_labels(adata.obs[context_col]),
            "target_labels": _used_labels(adata.obs[pert_col]),
            "n_ntc_ids": int(adata.obs[_NTC_COLUMN].nunique(dropna=True)),
            "obs_columns": obs_columns,
            "sample_cells": int(len(positions)),
            "sample_nnz": sample_nnz,
            "sample_sparsity": sample_sparsity,
            "library_size_quantiles": _quantiles(np.asarray(libraries, dtype=np.float64)),
        }
    finally:
        handle = getattr(adata, "file", None)
        if handle is not None:
            handle.close()


def _row_batches(
    indptr: np.ndarray,
    *,
    max_rows: int,
    max_values: int,
) -> Iterator[tuple[int, int]]:
    n_obs = int(indptr.size - 1)
    start = 0
    while start < n_obs:
        end = min(n_obs, start + max_rows)
        while end > start + 1 and int(indptr[end] - indptr[start]) > max_values:
            end -= 1
        yield start, end
        start = end


def _row_sums(chunk: np.ndarray, local_indptr: np.ndarray) -> np.ndarray:
    widths = np.diff(local_indptr)
    sums = np.zeros(widths.shape[0], dtype=np.float64)
    if chunk.size == 0 or widths.size == 0:
        return sums
    starts = local_indptr[:-1]
    in_range = starts < int(chunk.size)
    if not np.any(in_range):
        return sums
    if bool(np.all(in_range)):
        reduced = np.add.reduceat(chunk, starts).astype(np.float64, copy=False)
    else:
        reduced = np.zeros(widths.shape[0], dtype=np.float64)
        reduced[in_range] = np.add.reduceat(chunk, starts[in_range])
    if np.any(widths == 0):
        reduced = np.array(reduced, dtype=np.float64, copy=True)
        reduced[widths == 0] = 0
    return reduced


def _count_problem(chunk: np.ndarray) -> str | None:
    if np.issubdtype(chunk.dtype, np.integer):
        if np.any(chunk < 0):
            return "negative"
        return None
    if not np.issubdtype(chunk.dtype, np.floating):
        return "not_numeric"
    if not np.isfinite(chunk).all():
        return "non_finite"
    if np.any(chunk < 0):
        return "negative"
    if not np.all(chunk == np.trunc(chunk)):
        return "fractional"
    return None


def _quantiles(values: np.ndarray) -> dict[str, int | float]:
    if values.size == 0:
        raise InspectError("cannot summarize an empty count vector")
    computed = np.quantile(values.astype(np.float64, copy=False), _QUANTILES)
    return {f"q{q:g}": _num(float(value)) for q, value in zip(_QUANTILES, computed, strict=True)}


def _sample_positions(n_obs: int, sample_cells: int) -> np.ndarray:
    if n_obs <= sample_cells:
        return np.arange(n_obs, dtype=np.int64)
    return np.unique(np.linspace(0, n_obs - 1, num=sample_cells, dtype=np.int64))


def _used_labels(series: Any) -> list[str]:
    return list(dict.fromkeys(str(value) for value in series.tolist()))


def _open_bundle(
    bundle: Path,
    say: Callable[[str], None],
) -> tuple[Path, dict[str, Any], Callable[[], None]]:
    if bundle.is_dir():
        return bundle, {"kind": "directory"}, lambda: None
    if bundle.is_file() and bundle.suffix == ".zip":
        say("extracting archive members to a temporary directory")
        tmp = Path(_temporary_directory())
        meta: dict[str, Any] = {
            "kind": "zip",
            "container_name": bundle.name,
            "container_sha256": _sha256(bundle),
            "container_bytes": bundle.stat().st_size,
        }
        with zipfile.ZipFile(bundle) as archive:
            meta["members"] = _extract_flat(archive, tmp)
        return tmp, meta, lambda: shutil.rmtree(tmp, ignore_errors=True)
    raise InspectError("bundle must be a directory or a .zip archive")


def _temporary_directory() -> str:
    import tempfile

    return tempfile.mkdtemp(prefix="vcc26-controls-")


def _extract_flat(archive: zipfile.ZipFile, dest: Path) -> list[str]:
    names: list[str] = []
    for info in archive.infolist():
        if info.is_dir():
            continue
        name = info.filename
        if name != Path(name).name or name in {"", ".", ".."}:
            raise InspectError("archive member is not a flat file name")
        target = dest / name
        with archive.open(info, "r") as source, target.open("wb") as sink:
            shutil.copyfileobj(source, sink, length=1024 * 1024)
        names.append(name)
    return names


def _archive_record(
    root: Path,
    alias_root: str,
    expected: set[str],
    archive_meta: Mapping[str, Any],
    *,
    member_order: Sequence[str],
    files_by_name: Mapping[str, Mapping[str, Any]],
) -> dict[str, Any]:
    if archive_meta.get("kind") == "zip":
        return {
            "container": "zip",
            "alias": f"{alias_root}/{archive_meta['container_name']}",
            "sha256": archive_meta["container_sha256"],
            "bytes": archive_meta["container_bytes"],
            "members": list(archive_meta["members"]),
        }
    zip_path = root / _ARCHIVE_NAME
    if not zip_path.is_file():
        return {"container": "directory", "zip_present": False, "members": list(member_order)}
    with zipfile.ZipFile(zip_path) as archive:
        members = [info.filename for info in archive.infolist() if not info.is_dir()]
        unsafe = [name for name in members if name != Path(name).name or name in {"", ".", ".."}]
        if unsafe:
            raise InspectError("archive member is not a flat file name")
        if set(members) != expected:
            raise InspectError("archive members do not match the manifest file set")
        for info in archive.infolist():
            if info.is_dir():
                continue
            on_disk = files_by_name[info.filename]["bytes"]
            if int(info.file_size) != int(on_disk):
                raise InspectError(f"archive member size differs for {info.filename}")
    return {
        "container": "directory",
        "zip_present": True,
        "alias": f"{alias_root}/{_ARCHIVE_NAME}",
        "sha256": _sha256(zip_path),
        "bytes": zip_path.stat().st_size,
        "members": members,
    }


def _load_manifest(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise InspectError("bundle is missing manifest.json")
    try:
        loaded = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise InspectError("manifest.json is not JSON") from exc
    if not isinstance(loaded, dict):
        raise InspectError("manifest.json must contain an object")
    missing = [key for key in _MANIFEST_KEYS if key not in loaded]
    if missing:
        raise InspectError("manifest.json is missing " + ", ".join(missing))
    return loaded


def _read_symbols(path: Path, *, manifest_count: int, header_names: set[str]) -> list[str]:
    if not path.is_file():
        raise InspectError(f"bundle is missing {path.name}")
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise InspectError(f"{path.name} is empty")
    symbols = lines[1:] if lines[0] in header_names else lines
    if len(symbols) != manifest_count:
        raise InspectError(
            f"{path.name} has {len(symbols)} symbols, manifest lists {manifest_count}"
        )
    if any(not symbol for symbol in symbols):
        raise InspectError(f"{path.name} contains an empty symbol")
    return symbols


def _expected_names(labels: Sequence[str]) -> set[str]:
    names = {"manifest.json", "gene_names.csv", "pert_counts.csv"}
    for label in labels:
        if not isinstance(label, str) or not label.replace("-", "").replace("_", "").isalnum():
            raise InspectError("context label is not a safe file name")
        names.add(f"context_{label}.h5ad")
    return names


def _record_order(labels: Sequence[str]) -> list[str]:
    return [
        "manifest.json",
        "gene_names.csv",
        "pert_counts.csv",
        *[f"context_{label}.h5ad" for label in labels],
    ]


def _present_files(root: Path) -> set[str]:
    return {path.name for path in root.iterdir() if path.is_file()}


def _role(name: str) -> str:
    if name == "manifest.json":
        return "phase_manifest"
    if name == "gene_names.csv":
        return "gene_axis"
    if name == "pert_counts.csv":
        return "target_panel"
    return "control_matrix"


def _file_record(path: Path, alias_root: str, role: str) -> dict[str, Any]:
    return {
        "name": path.name,
        "alias": f"{alias_root}/{path.name}",
        "sha256": _sha256(path),
        "bytes": path.stat().st_size,
        "role": role,
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _symbol_hash(symbols: Sequence[str]) -> str:
    return hashlib.sha256("\n".join(symbols).encode("utf-8")).hexdigest()


def _duplicate_symbols(symbols: Sequence[str]) -> list[str]:
    seen: set[str] = set()
    duplicates: list[str] = []
    for symbol in symbols:
        if symbol in seen and symbol not in duplicates:
            duplicates.append(symbol)
        seen.add(symbol)
    return duplicates


def _first_mismatch(left: Sequence[str], right: Sequence[str]) -> int | None:
    for index, (a, b) in enumerate(zip(left, right, strict=False)):
        if a != b:
            return index
    if len(left) != len(right):
        return min(len(left), len(right))
    return None


def _as_int(value: object, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise InspectError(f"{name} must be an integer")
    return value


def _as_text(value: object, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise InspectError(f"{name} must be a non-empty string")
    return value


def _attr_text(value: object) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _num(value: float) -> int | float:
    if not math.isfinite(value):
        raise InspectError("summary produced a non-finite number")
    if abs(value - round(value)) < 1e-6:
        return int(round(value))
    return round(float(value), 8)


def _peak_rss_bytes() -> int:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return int(rss)
    return int(rss) * 1024
