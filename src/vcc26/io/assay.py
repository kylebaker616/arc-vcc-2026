"""Assay-control audit of extracted NTC matrices.

Two evidence classes stay in separate objects:

* ``reported_experimental_metadata`` is the phase manifest plus the roadmap
  v2.3 literature claims (10x Flex, about 20,000 UMIs as an experiment-level
  target median, 80% on-target selection, 400 cells).
* ``independently_measured`` is computed here from AnnData ``backed='r'``
  metadata and CSR row chunks. Context letters come from the manifest.
  Library depth is the per-cell sum of stored counts. Guide strata are filled
  only when an obs guide column is present.

The audit never materializes a dense gene-by-cell matrix and never writes
per-cell count vectors into the summary.
"""

from __future__ import annotations

import csv
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from vcc26.environment import apply_local_thread_caps
from vcc26.errors import InspectError
from vcc26.io.challenge_contract import context_labels
from vcc26.io.controls import (
    _GENE_HEADERS,
    LOCAL_RAM_LIMIT_BYTES,
    MAX_CHUNK_BYTES,
    _attr_text,
    _count_problem,
    _duplicate_symbols,
    _file_record,
    _first_mismatch,
    _load_manifest,
    _num,
    _peak_rss_bytes,
    _read_symbols,
    _record_order,
    _role,
    _row_batches,
    _row_sums,
    _symbol_hash,
)
from vcc26.io.phase import infer_stage, source_root_alias

DEPTH_QUANTILES = (0.1, 0.25, 0.5, 0.75, 0.9)
DEFAULT_CHUNK_ROWS = 128
REPORTED_INTENDED_MEDIAN_UMIS = 20_000
_GUIDE_FIELDS = ("ntc_id", "guide_id", "guide", "grna_id", "grna")
_IDENTITY_FIELDS = (
    "cell_line",
    "celltype",
    "tissue",
    "disease",
    "disease_status",
    "donor",
    "lineage",
)
_EFFICACY_FIELDS = (
    "knockdown_efficiency",
    "on_target_reduction",
    "guide_efficiency",
    "efficacy",
)
_PER_CELL_KEYS = frozenset({"library", "detected", "seen", "per_cell", "cells", "depths"})
_CSV_NOTE = (
    "reported_* columns are the phase manifest or roadmap v2.3 literature claims; "
    "measured_* columns are CSR reductions from this step"
)

CSV_COLUMNS = (
    "context",
    "context_label_source",
    "cell_line",
    "cell_line_inferred",
    "reported_control_cells",
    "measured_n_cells",
    "sample_count_match",
    "reported_n_ntc_ids",
    "measured_n_guides",
    "guide_field",
    "guide_field_present",
    "guide_field_guessed",
    "reported_intended_median_umis",
    "reported_depth_is_per_cell_constant",
    "constant_20000_applied",
    "depth_model",
    "measured_depth_is_constant",
    "measured_library_depth_median",
    "measured_library_depth_q10",
    "measured_library_depth_q25",
    "measured_library_depth_q75",
    "measured_library_depth_q90",
    "measured_library_depth_min",
    "measured_library_depth_max",
    "measured_library_depth_cv",
    "measured_n_cells_depth_exactly_20000",
    "fraction_zero",
    "fraction_zero_approximation",
    "fraction_zero_scope",
    "detected_genes_per_cell_median",
    "detected_genes_per_cell_q10",
    "detected_genes_per_cell_q25",
    "detected_genes_per_cell_q75",
    "detected_genes_per_cell_q90",
    "detected_genes_approximation",
    "detected_genes_scope",
    "official_gene_count",
    "official_gene_order_sha256",
    "gene_order_matches_official",
    "n_genes_measured",
    "n_genes_never_detected",
    "n_genes_missing_from_axis",
    "n_genes_extra_on_axis",
    "never_detected_is_official_axis_mask",
    "target_panel_count",
    "guide_median_depth_min",
    "guide_median_depth_max",
    "guide_median_depth_cv",
    "counts_are_integers",
    "stored_dtype",
    "missing_fields",
    "evidence_note",
)


def audit_controls(
    bundle: Path,
    *,
    chunk_rows: int = DEFAULT_CHUNK_ROWS,
    max_chunk_bytes: int = MAX_CHUNK_BYTES,
    ram_limit_bytes: int = LOCAL_RAM_LIMIT_BYTES,
    progress: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Summarize one extracted control directory.

    ``bundle`` is the directory that holds ``manifest.json``,
    ``gene_names.csv``, ``pert_counts.csv``, and ``context_<label>.h5ad``.
    Returned paths are aliases such as ``${VCC_DATA_ROOT}``.
    """

    apply_local_thread_caps()
    if chunk_rows < 1:
        raise InspectError("chunk_rows must be positive")
    if max_chunk_bytes < 1:
        raise InspectError("max_chunk_bytes must be positive")
    started = _timer()
    say = progress or (lambda _message: None)
    if not bundle.is_dir():
        raise InspectError("assay audit expects an extracted control directory")

    manifest_path = bundle / "manifest.json"
    manifest = _load_manifest(manifest_path)
    stage, partition_conflict = infer_stage(manifest)
    labels = context_labels(manifest)
    alias_root = source_root_alias(stage)
    say("hashing control tables")
    present = {path.name for path in bundle.iterdir() if path.is_file()}
    expected = set(_record_order(labels))
    missing_files = [name for name in _record_order(labels) if name not in present]
    if missing_files:
        raise InspectError("bundle is missing " + ", ".join(missing_files))
    files = [
        _file_record(bundle / name, alias_root, _role(name))
        for name in _record_order(labels)
        if name in expected
    ]
    hashed = {row["name"]: row for row in files}
    genes = _read_symbols(
        bundle / "gene_names.csv",
        manifest_count=_require_int(manifest.get("n_genes"), "n_genes"),
        header_names=_GENE_HEADERS,
    )
    pert_col = _require_text(manifest.get("pert_col"), "pert_col")
    context_col = _require_text(manifest.get("context_col"), "context_col")
    targets = _read_symbols(
        bundle / "pert_counts.csv",
        manifest_count=_require_int(manifest.get("n_constructs"), "n_constructs"),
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

    measured_contexts: list[dict[str, Any]] = []
    comparisons: list[dict[str, Any]] = []
    max_chunk_seen = 0
    for label in labels:
        say(f"reading context {label}")
        measured, comparison, chunk_seen = _audit_context(
            bundle / f"context_{label}.h5ad",
            label=label,
            manifest=manifest,
            genes=genes,
            alias_root=alias_root,
            chunk_rows=chunk_rows,
            max_chunk_bytes=max_chunk_bytes,
            file_sha=hashed[f"context_{label}.h5ad"]["sha256"],
            file_bytes=hashed[f"context_{label}.h5ad"]["bytes"],
            context_col=context_col,
            pert_col=pert_col,
            warnings=warnings,
        )
        max_chunk_seen = max(max_chunk_seen, chunk_seen)
        measured_contexts.append(measured)
        comparisons.append(comparison)

    missing_fields = _missing_fields(measured_contexts)
    for row in comparisons:
        row["missing_fields"] = _context_missing_names(missing_fields, row["context"])
    peak = _peak_rss_bytes()
    limits_respected = peak < ram_limit_bytes and max_chunk_seen <= max_chunk_bytes
    status = "fail" if not limits_respected else "pass_with_warnings" if warnings else "pass"
    gene_order = {
        "source": "gene_names.csv",
        "count": len(genes),
        "sha256": _symbol_hash(genes),
        "head": genes[:8],
        "tail": genes[-4:],
        "exact_order": list(genes),
    }
    target_panel = {
        "source": "pert_counts.csv",
        "count": len(targets),
        "sha256": _symbol_hash(targets),
        "head": targets[:8],
        "tail": targets[-4:],
        "exact_order": list(targets),
    }
    reported = _reported_metadata(manifest, stage)
    document: dict[str, Any] = {
        "step": "C01A",
        "format": "vcc26.assay_controls.v1",
        "status": status,
        "replaces_c01": False,
        "evidence_classes": {
            "reported_experimental_metadata": (
                "Phase manifest fields and roadmap v2.3 literature claims. "
                "This block is not computed from the count matrices."
            ),
            "independently_measured": (
                "CSR chunk reductions and obs/var metadata read in this step. "
                "Context letters are manifest labels."
            ),
        },
        "source_root_alias": alias_root,
        "stage": stage,
        "context_labels": list(labels),
        "context_label_source": "phase_manifest",
        "reported_experimental_metadata": reported,
        "independently_measured": {
            "kind": "independently_measured",
            "official_gene_order": gene_order,
            "target_panel": target_panel,
            "gene_axis_definitions": {
                "measured": "Var symbol with at least one positive count in these NTC cells.",
                "never_detected": (
                    "Present on the stored gene axis with no positive count in these NTC cells. "
                    "This is separate from a gene missing from the axis."
                ),
                "missing_from_axis": (
                    "Official gene_names.csv symbol with no matching var name. "
                    "An unmeasured gene stays missing and is not filled with zero."
                ),
            },
            "contexts": measured_contexts,
        },
        "comparison": comparisons,
        "missing_fields": missing_fields,
        "warnings": warnings,
        "hashes": {
            row["name"]: {
                "sha256": row["sha256"],
                "bytes": row["bytes"],
                "alias": row["alias"],
            }
            for row in files
        },
        "files": files,
        "read_mode": {
            "anndata_backed": "r",
            "csr_chunks": True,
            "densified_full_matrix": False,
            "full_data_array_loaded": False,
            "full_indices_array_loaded": False,
            "chunk_rows": chunk_rows,
            "max_chunk_bytes": max_chunk_bytes,
            "max_chunk_bytes_seen": max_chunk_seen,
        },
        "raw_cells_in_artifact": False,
        "resources": {
            "peak_rss_bytes": peak,
            "ram_limit_bytes": ram_limit_bytes,
            "limits_respected": limits_respected,
            "duration_s": round(_timer() - started, 3),
            "gpu_hours": 0,
            "cost_usd": 0,
            "platform_rss": "ru_maxrss",
        },
    }
    document["handoff"] = _handoff(document)
    _reject_per_cell_vectors(document)
    return document


def scientific_document(report: Mapping[str, Any]) -> dict[str, Any]:
    """Summary written to disk. Peak RSS and wall clock stay in the step file."""

    return {key: value for key, value in report.items() if key != "resources"}


def write_controls_summary_csv(path: Path, document: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = summary_csv_rows(document)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CSV_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def summary_csv_rows(document: Mapping[str, Any]) -> list[dict[str, str]]:
    gene_order = document["independently_measured"]["official_gene_order"]
    target_count = document["independently_measured"]["target_panel"]["count"]
    rows: list[dict[str, str]] = []
    for item in document["comparison"]:
        depth = item["library_depth"]
        quantiles = depth["measured_quantiles"]
        detected = item["detected_genes_per_cell"]
        detected_q = detected["measured_quantiles"]
        genes = item["genes"]
        guides = item["guides"]
        rows.append(
            {
                "context": _csv_cell(item["context"]),
                "context_label_source": _csv_cell(item["context_label_source"]),
                "cell_line": _csv_cell(item["cell_line"]),
                "cell_line_inferred": _csv_cell(item["cell_line_inferred"]),
                "reported_control_cells": _csv_cell(item["sample_count"]["reported_control_cells"]),
                "measured_n_cells": _csv_cell(item["sample_count"]["measured_n_cells"]),
                "sample_count_match": _csv_cell(item["sample_count"]["match"]),
                "reported_n_ntc_ids": _csv_cell(item["guides"]["reported_n_ntc_ids"]),
                "measured_n_guides": _csv_cell(guides["measured_n_guides"]),
                "guide_field": _csv_cell(guides["obs_field"]),
                "guide_field_present": _csv_cell(guides["present"]),
                "guide_field_guessed": _csv_cell(guides["guessed"]),
                "reported_intended_median_umis": _csv_cell(
                    depth["reported_experiment_target_median_umis"]
                ),
                "reported_depth_is_per_cell_constant": _csv_cell(
                    depth["reported_per_cell_constant"]
                ),
                "constant_20000_applied": _csv_cell(depth["constant_20000_applied"]),
                "depth_model": _csv_cell(depth["depth_model"]),
                "measured_depth_is_constant": _csv_cell(depth["measured_depth_is_constant"]),
                "measured_library_depth_median": _csv_cell(depth["measured_median"]),
                "measured_library_depth_q10": _csv_cell(quantiles["q0.1"]),
                "measured_library_depth_q25": _csv_cell(quantiles["q0.25"]),
                "measured_library_depth_q75": _csv_cell(quantiles["q0.75"]),
                "measured_library_depth_q90": _csv_cell(quantiles["q0.9"]),
                "measured_library_depth_min": _csv_cell(depth["measured_min"]),
                "measured_library_depth_max": _csv_cell(depth["measured_max"]),
                "measured_library_depth_cv": _csv_cell(depth["measured_cv"]),
                "measured_n_cells_depth_exactly_20000": _csv_cell(
                    depth["measured_n_cells_exactly_20000"]
                ),
                "fraction_zero": _csv_cell(item["fraction_zero"]["measured"]),
                "fraction_zero_approximation": _csv_cell(
                    item["fraction_zero"]["approximation"]
                ),
                "fraction_zero_scope": _csv_cell(item["fraction_zero"]["statistic_scope"]),
                "detected_genes_per_cell_median": _csv_cell(detected["measured_median"]),
                "detected_genes_per_cell_q10": _csv_cell(detected_q["q0.1"]),
                "detected_genes_per_cell_q25": _csv_cell(detected_q["q0.25"]),
                "detected_genes_per_cell_q75": _csv_cell(detected_q["q0.75"]),
                "detected_genes_per_cell_q90": _csv_cell(detected_q["q0.9"]),
                "detected_genes_approximation": _csv_cell(detected["approximation"]),
                "detected_genes_scope": _csv_cell(detected["statistic_scope"]),
                "official_gene_count": _csv_cell(gene_order["count"]),
                "official_gene_order_sha256": _csv_cell(gene_order["sha256"]),
                "gene_order_matches_official": _csv_cell(genes["order_matches_official"]),
                "n_genes_measured": _csv_cell(genes["n_measured"]),
                "n_genes_never_detected": _csv_cell(genes["n_never_detected"]),
                "n_genes_missing_from_axis": _csv_cell(genes["n_missing_from_axis"]),
                "n_genes_extra_on_axis": _csv_cell(genes["n_extra_on_axis"]),
                "never_detected_is_official_axis_mask": _csv_cell(
                    genes["never_detected_is_official_axis_mask"]
                ),
                "target_panel_count": _csv_cell(target_count),
                "guide_median_depth_min": _csv_cell(guides["across_guide_median_min"]),
                "guide_median_depth_max": _csv_cell(guides["across_guide_median_max"]),
                "guide_median_depth_cv": _csv_cell(guides["across_guide_median_cv"]),
                "counts_are_integers": _csv_cell(item["counts_are_integers"]),
                "stored_dtype": _csv_cell(item["stored_dtype"]),
                "missing_fields": "|".join(item["missing_fields"]),
                "evidence_note": _CSV_NOTE,
            }
        )
    return rows


def _audit_context(
    path: Path,
    *,
    label: str,
    manifest: Mapping[str, Any],
    genes: Sequence[str],
    alias_root: str,
    chunk_rows: int,
    max_chunk_bytes: int,
    file_sha: str,
    file_bytes: int,
    context_col: str,
    pert_col: str,
    warnings: list[dict[str, Any]],
) -> tuple[dict[str, Any], dict[str, Any], int]:
    scan = _scan_csr_assay(path, chunk_rows=chunk_rows, max_chunk_bytes=max_chunk_bytes)
    meta = _read_backed_metadata(
        path,
        keep_columns=(*_GUIDE_FIELDS, *_IDENTITY_FIELDS, context_col, pert_col),
    )
    if len(meta["var_names"]) != scan["n_vars"]:
        raise InspectError(f"{path.name} var length does not match CSR n_vars")
    var_names = meta["var_names"]
    order_matches = var_names == list(genes)
    mismatch = None if order_matches else _first_mismatch(var_names, genes)
    if not order_matches:
        warnings.append(
            {
                "code": "gene_order_mismatch",
                "context": label,
                "message": (
                    "var order differs from gene_names.csv. Never-detected symbols follow "
                    "the matrix axis and are not an official-axis mask."
                ),
                "first_mismatch_index": mismatch,
            }
        )
    var_dups = _duplicate_symbols(var_names)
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
    official_set = set(genes)
    var_set = set(var_names)
    missing_from_axis = [gene for gene in genes if gene not in var_set]
    extra_on_axis = [gene for gene in var_names if gene not in official_set]
    never_detected = [gene for gene, flag in zip(var_names, scan["seen"], strict=True) if not flag]
    n_measured = int(np.count_nonzero(scan["seen"]))
    gene_record = {
        "official_count": len(genes),
        "matrix_n_genes": scan["n_vars"],
        "order_matches_official": order_matches,
        "first_mismatch_index": mismatch,
        "n_measured": n_measured,
        "n_never_detected": len(never_detected),
        "n_missing_from_axis": len(missing_from_axis),
        "n_extra_on_axis": len(extra_on_axis),
        "missing_from_axis_head": missing_from_axis[:20],
        "extra_on_axis_head": extra_on_axis[:20],
        "never_detected_head": never_detected[:20],
        "never_detected_sha256": _symbol_hash(never_detected),
        "never_detected_is_official_axis_mask": order_matches,
    }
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
    if scan["n_stored_nonpositive"]:
        warnings.append(
            {
                "code": "stored_explicit_zeros",
                "context": label,
                "message": "CSR stores non-positive entries. Fraction zero uses positive entries.",
                "n_stored_nonpositive": scan["n_stored_nonpositive"],
            }
        )

    reported_block = _reported_context_block(manifest, label, warnings)
    if (
        reported_block["control_cells"] is not None
        and reported_block["control_cells"] != scan["n_obs"]
    ):
        warnings.append(
            {
                "code": "control_cell_count_differs",
                "context": label,
                "message": "measured cell count differs from the manifest control_cells field",
                "reported": reported_block["control_cells"],
                "measured": scan["n_obs"],
            }
        )

    obs_columns = meta["obs_columns"]
    guide_field = _select_guide_field(obs_columns)
    if guide_field is None:
        guide_depth = _empty_guide_depth("no ntc_id or guide column in obs")
        warnings.append(
            {
                "code": "guide_field_absent",
                "context": label,
                "message": (
                    "obs has no ntc_id, guide_id, guide, grna_id, or grna column. "
                    "Guide-stratified depth was left empty."
                ),
                "guessed": False,
            }
        )
    else:
        labels_arr, missing_mask = _column_labels(meta["obs_frame"][guide_field])
        guide_depth = _guide_depth_table(labels_arr, missing_mask, scan["library"])
        guide_depth["field"] = guide_field
        other_fields = [
            name for name in _GUIDE_FIELDS if name in obs_columns and name != guide_field
        ]
        guide_depth["other_guide_fields_present"] = other_fields
        if guide_depth["per_guide_truncated"]:
            warnings.append(
                {
                    "code": "guide_cardinality_truncated",
                    "context": label,
                    "message": (
                        "more than 200 guide ids; the per-guide table keeps the first 200 "
                        "in sorted order and the across-guide summary still uses every guide"
                    ),
                    "n_guides": guide_depth["n_guides"],
                }
            )
        reported_ntc = reported_block["n_ntc_ids"]
        if reported_ntc is not None and guide_depth["n_guides"] != reported_ntc:
            warnings.append(
                {
                    "code": "ntc_id_count_differs",
                    "context": label,
                    "message": "measured guide cardinality differs from manifest n_ntc_ids",
                    "reported": reported_ntc,
                    "measured": guide_depth["n_guides"],
                }
            )

    obs_context = (
        _labels_in_order(meta["obs_frame"][context_col]) if context_col in obs_columns else None
    )
    obs_targets = (
        _labels_in_order(meta["obs_frame"][pert_col]) if pert_col in obs_columns else None
    )
    if context_col not in obs_columns:
        warnings.append(
            {
                "code": "context_column_absent",
                "context": label,
                "message": (
                    "obs is missing the manifest context column. "
                    "The file label stays the manifest id."
                ),
                "column": context_col,
            }
        )
    elif obs_context != [label]:
        warnings.append(
            {
                "code": "context_metadata_differs_from_manifest",
                "context": label,
                "message": "obs context labels differ from the manifest label on this file",
                "expected": label,
                "observed": obs_context,
            }
        )
    if pert_col not in obs_columns:
        warnings.append(
            {
                "code": "target_column_absent",
                "context": label,
                "message": "obs is missing the manifest perturbation column",
                "column": pert_col,
            }
        )

    library = scan["library"]
    detected = scan["detected"]
    depth_quantiles = _quantiles(library)
    detected_quantiles = _quantiles(detected)
    depth_min = _num(float(library.min()))
    depth_max = _num(float(library.max()))
    denom = scan["n_obs"] * scan["n_vars"]
    fraction_zero = _num(1.0 - (scan["n_positive"] / denom))
    across = guide_depth["across_guides"]
    identity_values = {
        field: _unique_head(meta["obs_frame"][field]) if field in obs_columns else None
        for field in _IDENTITY_FIELDS
    }
    observed_line = _identity_scalar(identity_values["cell_line"])
    observed_tissue = _identity_scalar(identity_values["tissue"])
    observed_disease = _identity_scalar(identity_values["disease_status"]) or _identity_scalar(
        identity_values["disease"]
    )
    measured = {
        "context": label,
        "context_label_source": "phase_manifest",
        "alias": f"{alias_root}/context_{label}.h5ad",
        "sha256": file_sha,
        "bytes": file_bytes,
        "cell_line": observed_line,
        "cell_line_inferred": False,
        "identity_fields_observed": identity_values,
        "n_cells": {
            "value": scan["n_obs"],
            "approximation": False,
            "statistic_scope": "exact_obs",
            "method": "csr_indptr_length",
        },
        "n_genes_on_axis": scan["n_vars"],
        "library_depth": {
            "median": depth_quantiles["q0.5"],
            "quantiles": depth_quantiles,
            "min": depth_min,
            "max": depth_max,
            "cv": _cv(library),
            "n_cells_exactly_20000": _n_equal_int(library, REPORTED_INTENDED_MEDIAN_UMIS),
            "measured_depth_is_constant": depth_min == depth_max,
            "constant_20000_applied": False,
            "depth_model": "empirical_per_context_distribution",
            "approximation": False,
            "statistic_scope": "exact_all_cells",
            "method": "csr_chunk_row_sums",
            "quantile_method": "numpy.quantile linear",
        },
        "fraction_zero": {
            "value": fraction_zero,
            "approximation": False,
            "statistic_scope": "exact_all_entries",
            "method": "1 - positive_entries / (n_cells * n_genes)",
            "n_positive_entries": scan["n_positive"],
            "stored_nnz": scan["nnz"],
            "n_stored_nonpositive": scan["n_stored_nonpositive"],
        },
        "detected_genes_per_cell": {
            "median": detected_quantiles["q0.5"],
            "quantiles": detected_quantiles,
            "cv": _cv(detected),
            "approximation": False,
            "statistic_scope": "exact_all_cells",
            "method": "positive CSR entries per row, chunked",
        },
        "dispersion_proxies": {
            "approximation": False,
            "statistic_scope": "exact_all_cells",
            "library_depth_cv": _cv(library),
            "detected_genes_cv": _cv(detected),
            "note": (
                "Cell-level coefficients of variation. "
                "Gene-level negative-binomial dispersion is not estimated here."
            ),
        },
        "genes": gene_record,
        "guide_field": {
            "candidates_checked": list(_GUIDE_FIELDS),
            "present": [name for name in _GUIDE_FIELDS if name in obs_columns],
            "absent": [name for name in _GUIDE_FIELDS if name not in obs_columns],
            "used_for_stratification": guide_field,
            "guessed": False,
        },
        "guide_depth": guide_depth,
        "obs_columns": obs_columns,
        "obs_dtypes": meta["obs_dtypes"],
        "h5_keys": meta["h5_keys"],
        "uns_keys": meta["uns_keys"],
        "obs_context_labels": obs_context,
        "obs_target_labels": obs_targets,
        "counts_are_integers": scan["counts_are_integers"],
        "stored_dtype": scan["stored_dtype"],
        "backed": True,
    }
    comparison = {
        "context": label,
        "context_label_source": "phase_manifest",
        "cell_line": observed_line,
        "cell_line_inferred": False,
        "tissue": observed_tissue,
        "disease_status": observed_disease,
        "sample_count": {
            "reported_control_cells": reported_block["control_cells"],
            "measured_n_cells": scan["n_obs"],
            "match": reported_block["control_cells"] == scan["n_obs"],
        },
        "library_depth": {
            "reported_experiment_target_median_umis": REPORTED_INTENDED_MEDIAN_UMIS,
            "reported_per_cell_constant": False,
            "constant_20000_applied": False,
            "depth_model": "empirical_per_context_distribution",
            "measured_depth_is_constant": depth_min == depth_max,
            "measured_median": depth_quantiles["q0.5"],
            "measured_quantiles": depth_quantiles,
            "measured_min": depth_min,
            "measured_max": depth_max,
            "measured_cv": measured["library_depth"]["cv"],
            "measured_n_cells_exactly_20000": measured["library_depth"]["n_cells_exactly_20000"],
            "approximation": False,
            "statistic_scope": "exact_all_cells",
        },
        "fraction_zero": {
            "measured": fraction_zero,
            "approximation": False,
            "statistic_scope": "exact_all_entries",
        },
        "detected_genes_per_cell": {
            "measured_median": detected_quantiles["q0.5"],
            "measured_quantiles": detected_quantiles,
            "approximation": False,
            "statistic_scope": "exact_all_cells",
        },
        "genes": {
            "official_count": len(genes),
            "order_matches_official": order_matches,
            "first_mismatch_index": mismatch,
            "n_measured": n_measured,
            "n_never_detected": len(never_detected),
            "n_missing_from_axis": len(missing_from_axis),
            "n_extra_on_axis": len(extra_on_axis),
            "never_detected_is_official_axis_mask": order_matches,
        },
        "guides": {
            "reported_n_ntc_ids": reported_block["n_ntc_ids"],
            "obs_field": guide_field,
            "present": guide_field is not None,
            "guessed": False,
            "measured_n_guides": guide_depth["n_guides"],
            "across_guide_median_min": None if across is None else across["min_median"],
            "across_guide_median_max": None if across is None else across["max_median"],
            "across_guide_median_cv": None if across is None else across["cv_of_medians"],
        },
        "counts_are_integers": scan["counts_are_integers"],
        "stored_dtype": scan["stored_dtype"],
        "missing_fields": [],
    }
    return measured, comparison, scan["max_chunk_bytes"]


def _scan_csr_assay(
    path: Path,
    *,
    chunk_rows: int,
    max_chunk_bytes: int,
) -> dict[str, Any]:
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
        if n_obs < 1 or n_vars < 1:
            raise InspectError(f"{path.name} CSR shape is empty")
        if int(shape[0]) != n_obs:
            raise InspectError(f"{path.name} CSR shape does not match indptr")
        data = handle["X/data"]
        indices = handle["X/indices"]
        nnz = int(indptr[-1])
        if int(data.shape[0]) != nnz or int(indices.shape[0]) != nnz:
            raise InspectError(f"{path.name} CSR data and indices do not match indptr")
        itemsize = max(int(data.dtype.itemsize), int(indices.dtype.itemsize))
        if itemsize < 1:
            raise InspectError(f"{path.name} CSR dtype is empty")
        max_values = max(1, max_chunk_bytes // itemsize)
        library = np.zeros(n_obs, dtype=np.float64)
        detected = np.zeros(n_obs, dtype=np.float64)
        seen = np.zeros(n_vars, dtype=np.bool_)
        n_positive = 0
        n_nonpositive = 0
        counts_ok = True
        count_problem: str | None = None
        first_bad: int | None = None
        max_chunk_seen = 0
        for start, end in _row_batches(indptr, max_rows=chunk_rows, max_values=max_values):
            span = int(indptr[end] - indptr[start])
            if span == 0:
                continue
            estimated = span * itemsize
            if estimated > max_chunk_bytes:
                raise InspectError(
                    f"{path.name} CSR chunk would exceed {max_chunk_bytes} bytes; not reading it"
                )
            data_slice = slice(int(indptr[start]), int(indptr[end]))
            chunk = np.asarray(data[data_slice])
            index_chunk = np.asarray(indices[data_slice])
            max_chunk_seen = max(max_chunk_seen, int(chunk.nbytes), int(index_chunk.nbytes))
            if index_chunk.shape[0] != chunk.shape[0]:
                raise InspectError(f"{path.name} CSR data and indices chunk lengths differ")
            if index_chunk.size and (
                int(index_chunk.min()) < 0 or int(index_chunk.max()) >= n_vars
            ):
                raise InspectError(f"{path.name} CSR indices fall outside the gene axis")
            if chunk.size and counts_ok:
                problem = _count_problem(chunk)
                if problem is not None:
                    counts_ok = False
                    count_problem = problem
                    first_bad = start
            local = indptr[start : end + 1] - indptr[start]
            library[start:end] = _row_sums(chunk, local)
            positive = chunk > 0
            detected[start:end] = _row_sums(positive.astype(np.float64, copy=False), local)
            if np.any(positive):
                seen[index_chunk[positive]] = True
            n_positive += int(np.count_nonzero(positive))
            n_nonpositive += int(chunk.size - int(np.count_nonzero(positive)))
        stored_dtype = str(data.dtype)
    return {
        "n_obs": n_obs,
        "n_vars": n_vars,
        "nnz": nnz,
        "stored_dtype": stored_dtype,
        "counts_are_integers": counts_ok,
        "count_problem": count_problem,
        "first_bad_row": first_bad,
        "n_positive": n_positive,
        "n_stored_nonpositive": n_nonpositive,
        "library": library,
        "detected": detected,
        "seen": seen,
        "max_chunk_bytes": max_chunk_seen,
    }


def _read_backed_metadata(path: Path, *, keep_columns: Sequence[str]) -> dict[str, Any]:
    with h5py.File(path, "r") as handle:
        h5_keys = [str(key) for key in handle.keys()]
        uns_keys = [str(key) for key in handle["uns"].keys()] if "uns" in handle else []
    adata = ad.read_h5ad(path, backed="r")
    try:
        if not bool(getattr(adata, "isbacked", False)):
            raise InspectError(f"{path.name} did not open in backed mode")
        obs_columns = [str(column) for column in adata.obs.columns]
        var_names = [str(gene) for gene in adata.var_names]
        obs_dtypes = {column: str(adata.obs[column].dtype) for column in obs_columns}
        keep = [column for column in obs_columns if column in set(keep_columns)]
        frame = adata.obs.loc[:, keep].copy() if keep else adata.obs.iloc[:, 0:0].copy()
        return {
            "var_names": var_names,
            "obs_columns": obs_columns,
            "obs_dtypes": obs_dtypes,
            "obs_frame": frame,
            "h5_keys": h5_keys,
            "uns_keys": uns_keys,
        }
    finally:
        handle = getattr(adata, "file", None)
        if handle is not None:
            handle.close()


def _guide_depth_table(
    labels: np.ndarray,
    missing: np.ndarray,
    library: np.ndarray,
) -> dict[str, Any]:
    n_missing = int(np.count_nonzero(missing))
    labeled = ~missing
    if not np.any(labeled):
        depth = _empty_guide_depth("guide column has no labels")
        depth["n_cells_missing_label"] = n_missing
        return depth
    values = labels[labeled]
    depths = library[labeled]
    guides = np.unique(values)
    per_guide: list[dict[str, Any]] = []
    medians: list[float] = []
    for guide in guides.tolist():
        group = depths[values == guide]
        quantiles = _quantiles(group)
        medians.append(float(quantiles["q0.5"]))
        per_guide.append(
            {
                "guide": str(guide),
                "n_cells": int(group.size),
                "median": quantiles["q0.5"],
                "quantiles": quantiles,
            }
        )
    median_arr = np.asarray(medians, dtype=np.float64)
    truncated = len(per_guide) > 200
    across = {
        "n_guides": int(guides.size),
        "min_median": _num(float(median_arr.min())),
        "max_median": _num(float(median_arr.max())),
        "median_of_medians": _quantiles(median_arr)["q0.5"],
        "cv_of_medians": _cv(median_arr) if median_arr.size >= 2 else None,
        "range_of_medians": _num(float(median_arr.max() - median_arr.min())),
        "variation_defined": bool(median_arr.size >= 2),
    }
    return {
        "available": True,
        "guessed": False,
        "field": None,
        "n_guides": int(guides.size),
        "n_cells_labeled": int(np.count_nonzero(labeled)),
        "n_cells_missing_label": n_missing,
        "per_guide_truncated": truncated,
        "per_guide": per_guide[:200],
        "across_guides": across,
        "reason": None,
        "other_guide_fields_present": [],
    }


def _empty_guide_depth(reason: str) -> dict[str, Any]:
    return {
        "available": False,
        "guessed": False,
        "field": None,
        "n_guides": None,
        "n_cells_labeled": 0,
        "n_cells_missing_label": 0,
        "per_guide_truncated": False,
        "per_guide": [],
        "across_guides": None,
        "reason": reason,
        "other_guide_fields_present": [],
    }


def _reported_metadata(manifest: Mapping[str, Any], stage: str) -> dict[str, Any]:
    return {
        "kind": "reported_experimental_metadata",
        "literature_review_in_this_step": (
            "Read docs/ARC_VCC_2026_Winning_Engineering_Roadmap.md v2.3 section "
            "'October 14 evidence update'. The Cell paper, the Arc article, and the "
            "authenticated datasets page were not re-fetched in this step."
        ),
        "literature": {
            "roadmap_version": "2.3",
            "roadmap_section": (
                "October 14 evidence update — dataset page + 2026 Cell commentary "
                "+ Arc assay methods"
            ),
            "sources": [
                {
                    "id": "cell_2026_commentary",
                    "citation": (
                        "Virtual Cell Challenge 2026: Benchmarking zero-shot generalization "
                        "across cellular contexts"
                    ),
                    "doi": "10.1016/j.cell.2026.08.004",
                },
                {
                    "id": "arc_behind_the_data_2026_10_01",
                    "url": "https://arcinstitute.org/news/behind-the-data-virtual-cell-challenge-2026",
                },
                {
                    "id": "roadmap_v2_3",
                    "path": "docs/ARC_VCC_2026_Winning_Engineering_Roadmap.md",
                },
            ],
            "claims": {
                "assay_family": {
                    "value": "10x Flex",
                    "measured_in_this_step": False,
                    "source_ids": ["cell_2026_commentary", "arc_behind_the_data_2026_10_01"],
                },
                "perturbation_modality": {
                    "value": "CRISPRi",
                    "measured_in_this_step": False,
                    "source_ids": ["cell_2026_commentary", "roadmap_v2_3"],
                },
                "on_target_selection": {
                    "statement": (
                        "at least 80% median observed on-target transcript reduction "
                        "for selected challenge perturbations"
                    ),
                    "threshold_fraction": 0.8,
                    "measured_in_this_step": False,
                    "per_target_labels_in_this_bundle": False,
                    "applied_as_decoder_multiplier": False,
                    "source_ids": ["arc_behind_the_data_2026_10_01", "roadmap_v2_3"],
                },
                "intended_library_depth": {
                    "statement": "about 20,000 UMIs/cell as an experiment-level target median",
                    "value_umis": REPORTED_INTENDED_MEDIAN_UMIS,
                    "per_cell_constant": False,
                    "measured_in_this_step": False,
                    "applied_as_decoder_constant": False,
                    "source_ids": ["arc_behind_the_data_2026_10_01", "roadmap_v2_3"],
                },
                "cells_per_perturbation": {
                    "value": 400,
                    "measured_in_this_step": False,
                    "source_ids": ["arc_behind_the_data_2026_10_01", "roadmap_v2_3"],
                },
                "cell_line_identity": {
                    "value": None,
                    "status": "withheld",
                    "inferred": False,
                    "source_ids": ["roadmap_v2_3"],
                },
            },
        },
        "manifest": {
            "stage": stage,
            "document": dict(manifest),
        },
    }


def _reported_context_block(
    manifest: Mapping[str, Any],
    label: str,
    warnings: list[dict[str, Any]],
) -> dict[str, int | None]:
    per_context = manifest.get("per_context")
    block = per_context.get(label) if isinstance(per_context, Mapping) else None
    if not isinstance(block, Mapping):
        warnings.append(
            {
                "code": "manifest_context_block_missing",
                "context": label,
                "message": "manifest per_context has no block for this label",
            }
        )
        return {"control_cells": None, "n_ntc_ids": None}
    cells = block.get("control_cells")
    ntc = block.get("n_ntc_ids")
    if isinstance(cells, bool) or not isinstance(cells, int):
        cells = None
        warnings.append(
            {
                "code": "manifest_control_cells_unreadable",
                "context": label,
                "message": "manifest control_cells is not an integer",
            }
        )
    if isinstance(ntc, bool) or not isinstance(ntc, int):
        ntc = None
        warnings.append(
            {
                "code": "manifest_n_ntc_ids_unreadable",
                "context": label,
                "message": "manifest n_ntc_ids is not an integer",
            }
        )
    return {"control_cells": cells, "n_ntc_ids": ntc}


def _missing_fields(contexts: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    column_sets = [(ctx["context"], set(ctx["obs_columns"])) for ctx in contexts]
    for field, reason in (
        *((name, "absent_from_obs_withheld_identity") for name in _IDENTITY_FIELDS),
        *((name, "absent_from_ntc_obs_efficacy_unobserved") for name in _EFFICACY_FIELDS),
    ):
        absent = [label for label, columns in column_sets if field not in columns]
        if len(absent) == len(column_sets):
            rows.append(
                {
                    "field": field,
                    "context": None,
                    "reason": reason,
                    "guessed": False,
                }
            )
        else:
            for label in absent:
                rows.append(
                    {
                        "field": field,
                        "context": label,
                        "reason": reason,
                        "guessed": False,
                    }
                )
    for ctx in contexts:
        if ctx["guide_field"]["used_for_stratification"] is None:
            rows.append(
                {
                    "field": "ntc_id",
                    "context": ctx["context"],
                    "reason": "obs_guide_column_absent",
                    "guessed": False,
                }
            )
    return rows


def _context_missing_names(rows: Sequence[Mapping[str, Any]], label: str) -> list[str]:
    names = [
        str(row["field"])
        for row in rows
        if row["context"] is None or row["context"] == label
    ]
    return list(dict.fromkeys(names))


def _select_guide_field(columns: Sequence[str]) -> str | None:
    present = set(columns)
    for name in _GUIDE_FIELDS:
        if name in present:
            return name
    return None


def _column_labels(series: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    cleaned = series.astype(object).where(~series.isna(), other="")
    labels = cleaned.astype(str).to_numpy()
    missing = labels == ""
    return labels, missing


def _labels_in_order(series: pd.Series) -> list[str]:
    labels, missing = _column_labels(series)
    ordered: list[str] = []
    for label, is_missing in zip(labels.tolist(), missing.tolist(), strict=True):
        if is_missing or label in ordered:
            continue
        ordered.append(str(label))
    return ordered


def _identity_scalar(record: Mapping[str, Any] | None) -> str | None:
    if record is None:
        return None
    head = record.get("values_head") or []
    if not head:
        return None
    return "|".join(str(value) for value in head)


def _unique_head(series: pd.Series) -> dict[str, Any]:
    labels = _labels_in_order(series)
    return {
        "n_unique": len(labels),
        "values_head": labels[:20],
        "truncated": len(labels) > 20,
        "inferred": False,
    }


def _quantiles(values: np.ndarray) -> dict[str, int | float]:
    if values.size == 0:
        raise InspectError("cannot summarize an empty count vector")
    computed = np.quantile(values.astype(np.float64, copy=False), DEPTH_QUANTILES)
    return {
        f"q{q:g}": _num(float(value))
        for q, value in zip(DEPTH_QUANTILES, computed, strict=True)
    }


def _cv(values: np.ndarray) -> int | float | None:
    if values.size == 0:
        return None
    mean = float(np.asarray(values, dtype=np.float64).mean())
    if mean == 0.0:
        return None
    deviation = float(np.asarray(values, dtype=np.float64).std(ddof=0))
    return _num(deviation / mean)


def _n_equal_int(values: np.ndarray, target: int) -> int:
    return int(np.count_nonzero(np.abs(values - float(target)) <= 1e-3))


def _handoff(document: Mapping[str, Any]) -> dict[str, str]:
    literature = document["reported_experimental_metadata"]["literature"]["claims"]
    depth_claim = literature["intended_library_depth"]["statement"]
    selection = literature["on_target_selection"]["statement"]
    parts: list[str] = []
    for row in document["comparison"]:
        depth = row["library_depth"]
        guides = row["guides"]
        if guides["present"]:
            guide_bit = (
                f"{guides['obs_field']} present with {guides['measured_n_guides']} guides, "
                f"guide-median depth {guides['across_guide_median_min']} to "
                f"{guides['across_guide_median_max']}"
            )
        else:
            guide_bit = "guide field absent and left missing"
        parts.append(
            f"Context {row['context']}: measured n={row['sample_count']['measured_n_cells']}, "
            f"median depth {depth['measured_median']} "
            f"(q10 {depth['measured_quantiles']['q0.1']}, "
            f"q90 {depth['measured_quantiles']['q0.9']}), "
            f"fraction zero {row['fraction_zero']['measured']}, "
            f"detected-gene median {row['detected_genes_per_cell']['measured_median']}, "
            f"{guide_bit}."
        )
    return {
        "reported_experimental_metadata": (
            "This block is the phase manifest plus roadmap v2.3. "
            f"The roadmap records Arc's 1 October 2026 assay note: {selection}; "
            f"{depth_claim}; perturbations subsampled to 400 cells; assay family 10x Flex; "
            "modality CRISPRi. Cell-line identity is withheld. "
            "The 20,000 UMI figure stays an experiment-level reported target median. "
            "The 80% figure stays a perturbation-selection threshold."
        ),
        "independently_measured_control_summaries": " ".join(parts),
    }


def _reject_per_cell_vectors(document: Mapping[str, Any]) -> None:
    for ctx in document["independently_measured"]["contexts"]:
        leaked = _PER_CELL_KEYS.intersection(ctx)
        if leaked:
            raise InspectError("refusing to store per-cell vectors: " + ", ".join(sorted(leaked)))
        for row in ctx["guide_depth"]["per_guide"]:
            leaked = _PER_CELL_KEYS.intersection(row)
            if leaked:
                raise InspectError(
                    "refusing to store per-cell vectors: " + ", ".join(sorted(leaked))
                )


def _csv_cell(value: object) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def _require_int(value: object, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise InspectError(f"{name} must be an integer")
    return value


def _require_text(value: object, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise InspectError(f"{name} must be a non-empty string")
    return value


def _timer() -> float:
    import time

    return time.perf_counter()
