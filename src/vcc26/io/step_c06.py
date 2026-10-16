"""C06 count decoder for the frozen essential-only W1 checkpoint.

The checkpoint is read and hashed. It is not refit and not rewritten. GWPS,
DepMap, PIE, and donor-response memory are not inputs. Sealed Jiang files are
byte-hashed and not parsed. Official scores are not claimed.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import time
from pathlib import Path
from typing import Any

import numpy as np

from vcc26.compliance.permissions import check_permissions, default_permissions_path
from vcc26.data.hashing import file_hash
from vcc26.environment import fingerprint
from vcc26.errors import ContractError, DataError, VCCError
from vcc26.inference.memory import peak_rss_bytes
from vcc26.inference.ntc_calibrate import calibrate_context, dispersion_summary
from vcc26.inference.ntc_decoder import (
    align_logfc,
    center_summary,
    compare_rates,
    rate_plan,
    realized_summary,
    sample_target_counts,
    task_seed,
)
from vcc26.io.challenge_contract import (
    CELLS_PER_TARGET,
    N_GENES,
    N_PREDICTED_CELLS,
    N_TARGETS,
    prediction_task_order,
)
from vcc26.io.controls import _symbol_hash, write_public_json
from vcc26.io.h5ad_stream import assemble_h5ad, finished_shard, write_task_shard
from vcc26.io.step_c01 import capture_git, redact_local_paths
from vcc26.io.step_c05 import _verify_frozen
from vcc26.model.w1 import checkpoint_weights_sha256, load_w1_checkpoint, predict_checkpoint
from vcc26.pipeline.boundaries import DataRef, assert_inference_inputs
from vcc26.runtime.watchdog import collect_watchdog

FROZEN_WEIGHTS_SHA256 = "fa08a476e8edd85b8ca23fe906c8c47ca0c446000a224240f1e55524c33fc876"
OFFICIAL_GENE_FILE_SHA256 = "25bfa66715e186bebabce7ac788bbcea47e2bf59ca70be1f8f3a06f2f0e47201"
OFFICIAL_PERT_FILE_SHA256 = "f57edd7b912ebd718efc7ee9d0f334772513e7cc418d133ce525470e373b3276"
OFFICIAL_GENE_ORDER_SHA256 = "e7f9a3f37c34fac61d98d2478eceec0806e2dffd19df49c7b9eb2f258fa42529"
OFFICIAL_H5_SHA256 = {
    "context_A.h5ad": "f22e71968487d3da9402769dcd0c73a47851fad4cd7dd25510283c923031fe3e",
    "context_B.h5ad": "41557555b3febf6db19fd930b4dd7db88941840077bf985d14dfff959c782380",
    "context_C.h5ad": "e090e7c7cfdd0006f689214ba38ba0cd2669578e89c9bc325b65f0bd940c02e0",
}
OFFICIAL_FILES = (
    "manifest.json",
    "gene_names.csv",
    "pert_counts.csv",
    "context_A.h5ad",
    "context_B.h5ad",
    "context_C.h5ad",
)
_GENE_HEADERS = frozenset({"gene_name", "gene", "genes", "gene_symbol", "gene_names"})
_PERT_HEADERS = frozenset({"target_gene", "perturbation", "gene"})
_SIX = ("PDS", "EXPR", "JAC", "NMAE", "FID", "REACH")


def write_c06(
    step_out: Path,
    *,
    repo: Path,
    checkpoint_path: Path,
    bundle: Path,
    processed_dir: Path,
    out_dir: Path,
    command: str,
    seed: int = 0,
    allow_fixture: bool = False,
    max_contexts: int | None = None,
    max_targets: int | None = None,
    cells_per_target: int | None = None,
    diagnostic_cells: int | None = None,
    permissions_path: Path | None = None,
    run_vcc_prep: bool = True,
) -> dict[str, Any]:
    """Build the C06 report. Missing NTC matrices block packaging; they are not invented."""

    started = time.perf_counter()
    checkpoint_before = _existing_hash(checkpoint_path)
    family_path = checkpoint_path.with_name("w1_dev_never_trained_target.npz")
    sidecar_path = checkpoint_path.with_suffix(".json")
    family_before = _existing_hash(family_path)
    sidecar_before = _existing_hash(sidecar_path)
    sealed_before: dict[str, str] | None = None
    document: dict[str, Any]
    try:
        if not allow_fixture:
            sealed_before = _verify_frozen(processed_dir)
        document = _run(
            repo=repo,
            checkpoint_path=checkpoint_path,
            bundle=bundle,
            processed_dir=processed_dir,
            out_dir=out_dir,
            command=command,
            seed=seed,
            allow_fixture=allow_fixture,
            max_contexts=max_contexts,
            max_targets=max_targets,
            cells_per_target=cells_per_target,
            diagnostic_cells=diagnostic_cells,
            permissions_path=permissions_path or default_permissions_path(),
            run_vcc_prep=run_vcc_prep,
            started=started,
            sealed_before=sealed_before,
        )
    except VCCError as exc:
        document = _failure(
            repo=repo,
            command=command,
            started=started,
            exc=exc,
            allow_fixture=allow_fixture,
        )
    document["checkpoint_preservation"] = _preservation(
        checkpoint_path,
        checkpoint_before,
        family_path,
        family_before,
        sidecar_path,
        sidecar_before,
        processed_dir,
        sealed_before,
        allow_fixture=allow_fixture,
    )
    if document["checkpoint_preservation"]["checkpoint_changed"]:
        document["status"] = "fail"
        document["packaging_blocker"] = "the frozen C05 checkpoint changed during C06"
    write_public_json(step_out, _jsonable(document))
    return document


def _run(
    *,
    repo: Path,
    checkpoint_path: Path,
    bundle: Path,
    processed_dir: Path,
    out_dir: Path,
    command: str,
    seed: int,
    allow_fixture: bool,
    max_contexts: int | None,
    max_targets: int | None,
    cells_per_target: int | None,
    diagnostic_cells: int | None,
    permissions_path: Path,
    run_vcc_prep: bool,
    started: float,
    sealed_before: dict[str, str] | None,
) -> dict[str, Any]:
    permissions = check_permissions(path=permissions_path)
    _assert_champion_permissions(permissions)
    assert_inference_inputs(
        (
            DataRef("frozen_model_weights", "alias://checkpoints/c05/w1_dev_whole_context.npz"),
            DataRef("official_control_features", "alias://VCC_DATA_ROOT/controls"),
            DataRef("phase_manifest", "alias://VCC_DATA_ROOT/manifest.json"),
        )
    )
    if not checkpoint_path.is_file():
        raise DataError("C05 checkpoint is missing")
    loaded = load_w1_checkpoint(checkpoint_path)
    digest = checkpoint_weights_sha256(loaded)
    official_checkpoint = checkpoint_path.name == "w1_dev_whole_context.npz" or not allow_fixture
    if official_checkpoint and digest != FROZEN_WEIGHTS_SHA256:
        raise DataError("checkpoint weights hash is not the frozen C05 essential-only baseline")
    if loaded["contains_perturbation_labels"]:
        raise DataError("C05 checkpoint claims to contain perturbation labels")
    if not allow_fixture and str(loaded["fold_id"]) != "dev_whole_context":
        raise DataError("C06 requires the dev_whole_context checkpoint")
    tables = _read_bundle(bundle)
    genes = tables["genes"]
    targets = tables["targets"]
    if official_checkpoint and not allow_fixture:
        _require_official_tables(tables)
    contexts = tables["contexts"]
    if contexts is None:
        selected_contexts: tuple[str, ...] = ()
        selected_targets = tuple(targets)
    else:
        selected_contexts = tuple(contexts)
        selected_targets = tuple(targets)
        if max_contexts is not None:
            selected_contexts = selected_contexts[:max_contexts]
        if max_targets is not None:
            selected_targets = selected_targets[:max_targets]
        prediction_task_order({"contexts": selected_contexts}, selected_targets)
    cells = _cells_per_target(tables["manifest"], cells_per_target, allow_fixture)
    stage_a = _stage_a(loaded, genes, selected_targets or tuple(targets))
    missing = _missing_inputs(bundle, tables, allow_fixture)
    watchdog = collect_watchdog(persistent_root=Path("/workspace"), started_at=started)
    base = _base_document(
        repo=repo,
        command=command,
        started=started,
        loaded=loaded,
        digest=digest,
        tables=tables,
        stage_a=stage_a,
        permissions=permissions,
        seed=seed,
        cells_per_target=cells,
        watchdog=watchdog,
        sealed_before=sealed_before,
        allow_fixture=allow_fixture,
    )
    if missing:
        base["status"] = "blocked"
        base["submission_packaged"] = False
        base["official_submission"] = False
        base["packaging_blocker"] = (
            "measured NTC controls are incomplete: " + ", ".join(missing)
        )
        base["count_distribution_blocker"] = {
            "measured": False,
            "implausible": None,
            "reason": (
                "The zero-effect NTC-resampling comparator did not run because "
                "the context count matrices are not available."
            ),
        }
        base["ready_for_c07"] = False
        base["ready_for_c08"] = False
        base["next_step"] = (
            "Restore manifest.json and context_A/B/C.h5ad under ${VCC_DATA_ROOT} "
            "with the C01 SHA-256 values, then rerun uv run vcc26 decode-c06. "
            "Do not refit W1. Do not open sealed Jiang responses. Do not promote "
            "GWPS, DepMap, or PIE."
        )
        _finish(base, started)
        return base

    assert contexts is not None
    calibrations = []
    for context in selected_contexts:
        matrix_path = bundle / f"context_{context}.h5ad"
        if not allow_fixture:
            observed = file_hash(matrix_path)
            expected = OFFICIAL_H5_SHA256[f"context_{context}.h5ad"]
            if observed != expected:
                raise DataError(f"context_{context}.h5ad hash is not the C01 control file")
        calibration = calibrate_context(
            matrix_path,
            context=context,
            genes=tuple(genes),
            control_label=str(tables["manifest"].get("control_label", "non-targeting")),
        )
        if not calibration.counts_are_integers:
            raise ContractError(f"context {context} controls are not integer counts")
        calibrations.append(calibration)
    by_context = {item.context: item for item in calibrations}
    comparisons = _compare_contexts(
        calibrations,
        stage_a,
        seed=seed,
        diagnostic_cells=diagnostic_cells or min(cells, 400),
    )
    distribution_blocker = _distribution_blocker(comparisons)
    probe = None
    if len(selected_contexts) > 2 or len(selected_targets) > 3:
        probe = _generate(
            out_dir / "probe",
            contexts=selected_contexts[:2],
            targets=selected_targets[:3],
            cells_per_target=cells,
            genes=genes,
            stage_a=stage_a,
            by_context=by_context,
            seed=seed,
        )
    full = _generate(
        out_dir,
        contexts=selected_contexts,
        targets=selected_targets,
        cells_per_target=cells,
        genes=genes,
        stage_a=stage_a,
        by_context=by_context,
        seed=seed,
    )
    official_shape = (
        not allow_fixture
        and full["n_obs"] == N_PREDICTED_CELLS
        and full["n_vars"] == N_GENES
        and len(selected_contexts) == 3
        and len(selected_targets) == N_TARGETS
        and cells == CELLS_PER_TARGET
    )
    prep = None
    packaging_blocker = None
    vcc_path = out_dir / "validation_model.vcc"
    if official_shape and run_vcc_prep:
        prep = _run_prep(
            full["h5ad"],
            genes_csv=bundle / "gene_names.csv",
            perts_csv=bundle / "pert_counts.csv",
            vcc_path=vcc_path,
        )
        if prep["exit_code"] != 0:
            packaging_blocker = "vcc prep did not accept the prediction file"
    elif official_shape and not run_vcc_prep:
        packaging_blocker = "vcc prep was not run"
    elif not allow_fixture:
        packaging_blocker = "prediction file is not the full 360,000-cell official shape"
    base["status"] = "blocked" if packaging_blocker else "pass"
    base["submission_packaged"] = prep is not None and prep["exit_code"] == 0 and vcc_path.is_file()
    base["official_submission"] = bool(base["submission_packaged"])
    base["packaging_blocker"] = packaging_blocker
    base["count_distribution_blocker"] = distribution_blocker
    base["controls"] = [_public_calibration(item) for item in calibrations]
    base["comparator"] = comparisons
    base["probe"] = probe
    base["prediction"] = {
        "h5ad": _alias(full["h5ad"]),
        "h5ad_sha256": file_hash(Path(full["h5ad"])),
        "h5ad_bytes": Path(full["h5ad"]).stat().st_size,
        "validation": {key: value for key, value in full.items() if key != "h5ad"},
        "shards_reused": full["shards_reused"],
        "shards_written": full["shards_written"],
    }
    base["vcc_prep"] = prep
    if base["submission_packaged"]:
        base["prediction"]["vcc"] = _alias(vcc_path)
        base["prediction"]["vcc_sha256"] = file_hash(vcc_path)
        base["prediction"]["vcc_bytes"] = vcc_path.stat().st_size
    base["ready_for_c07"] = bool(base["submission_packaged"])
    base["ready_for_c08"] = False
    if base["ready_for_c07"]:
        base["next_step"] = (
            "C07 may score this packaged file and must report the count-distribution "
            "result beside any number. C06 does not claim an official-score improvement. "
            "Do not refit W1 and do not promote GWPS, DepMap, or PIE."
        )
    else:
        base["next_step"] = (
            "C07 is not ready: the official .vcc was not produced. "
            "Keep the frozen C05 checkpoint. Do not promote GWPS, DepMap, or PIE."
        )
    _finish(base, started)
    return base


def _stage_a(
    loaded: dict[str, Any],
    genes: list[str],
    targets: tuple[str, ...],
) -> dict[str, Any]:
    if not targets:
        raise ContractError("target panel is empty")
    predicted = predict_checkpoint(loaded, targets)
    max_abs = float(np.max(np.abs(predicted - predicted[0])))
    identical = max_abs <= 1e-8
    if identical:
        shared = align_logfc(genes, loaded["genes"], predicted[0])
        alignments = {target: shared for target in targets}
    else:
        alignments = {
            target: align_logfc(genes, loaded["genes"], row)
            for target, row in zip(targets, predicted, strict=True)
        }
    summary = center_summary(predicted[0], alignments[targets[0]])
    overlap = len(set(targets) & set(loaded["targets"]))
    return {
        "genes": alignments,
        "shared_profile": identical,
        "max_abs_difference_across_targets": max_abs,
        "panel_training_overlap": overlap,
        "all_targets_receive_center": identical and overlap == 0,
        "summary": summary,
        "lambda": float(loaded["lambda"]),
        "shrunk_coefficient_max_abs": float(np.max(np.abs(loaded["shrunk_coefficients"]))),
    }


def _compare_contexts(
    calibrations: list[Any],
    stage_a: dict[str, Any],
    *,
    seed: int,
    diagnostic_cells: int,
) -> list[dict[str, Any]]:
    rows = []
    sample_target = next(iter(stage_a["genes"]))
    for index, calibration in enumerate(calibrations):
        aligned = stage_a["genes"][sample_target]
        plan = rate_plan(calibration.gene_sum, aligned["logfc"], aligned["on_axis"])
        comparison = compare_rates(
            plan,
            gene_nnz=calibration.gene_nnz,
            n_cells=calibration.n_cells,
            library_sizes=calibration.library_sizes,
        )
        n_diag = min(diagnostic_cells, 400)
        zero_effect = realized_summary(
            plan["p_ntc"],
            calibration.library_sizes,
            n_diag,
            task_seed(seed, 1_000_000 + index),
        )
        conditioned = realized_summary(
            plan["p_w1"],
            calibration.library_sizes,
            n_diag,
            task_seed(seed, 2_000_000 + index),
        )
        rows.append(
            {
                "context": calibration.context,
                "shared_profile_applied": stage_a["shared_profile"],
                "analytical": comparison,
                "realized_zero_effect": zero_effect,
                "realized_w1_center": conditioned,
                "copies_ntc_rows": False,
            }
        )
    if not stage_a["shared_profile"]:
        raise ContractError(
            "C06 on this checkpoint expects one shared training-center profile; "
            "refusing to package target-specific rates from a different checkpoint"
        )
    return rows


def _distribution_blocker(comparisons: list[dict[str, Any]]) -> dict[str, Any] | None:
    reasons: list[str] = []
    technical = False
    for row in comparisons:
        analytical = row["analytical"]
        if analytical["center_shift_implausible"]:
            reasons.extend(f"{row['context']}: {reason}" for reason in analytical["reasons"])
        match = analytical.get("technical_match") or {}
        if match.get("exceeds_threshold"):
            technical = True
            reasons.append(
                f"{row['context']}: multinomial zero-rate MAE "
                f"{match['zero_rate_mae']} exceeds {match['threshold']}"
            )
    if not reasons:
        return None
    return {
        "measured": True,
        "implausible": any(row["analytical"]["center_shift_implausible"] for row in comparisons),
        "technical_zero_rate_mismatch": technical,
        "reasons": reasons,
        "blocks_file": False,
        "blocks_score_claim": True,
    }


def _generate(
    out_dir: Path,
    *,
    contexts: tuple[str, ...],
    targets: tuple[str, ...],
    cells_per_target: int,
    genes: list[str],
    stage_a: dict[str, Any],
    by_context: dict[str, Any],
    seed: int,
) -> dict[str, Any]:
    shard_dir = out_dir / "shards"
    shard_dir.mkdir(parents=True, exist_ok=True)
    written = 0
    reused = 0
    plans: dict[str, Any] = {}
    for context in contexts:
        calibration = by_context[context]
        aligned = stage_a["genes"][targets[0]]
        plans[context] = rate_plan(calibration.gene_sum, aligned["logfc"], aligned["on_axis"])
    for index, (context, target) in enumerate(
        (context, target) for context in contexts for target in targets
    ):
        existing = finished_shard(
            shard_dir,
            index=index,
            context=context,
            target_gene=target,
            n_cells=cells_per_target,
            n_genes=len(genes),
        )
        if existing is not None:
            reused += 1
            continue
        counts = sample_target_counts(
            plans[context]["p_w1"],
            by_context[context].library_sizes,
            cells_per_target,
            task_seed(seed, index),
        )
        write_task_shard(
            shard_dir,
            index=index,
            matrix=counts,
            context=context,
            target_gene=target,
            n_genes=len(genes),
        )
        written += 1
        del counts
    h5ad = out_dir / "validation_model.h5ad"
    validation = assemble_h5ad(
        shard_dir,
        h5ad,
        genes=genes,
        contexts=contexts,
        targets=targets,
        cells_per_target=cells_per_target,
    )
    validation["h5ad"] = h5ad.as_posix()
    validation["shards_written"] = written
    validation["shards_reused"] = reused
    return validation


def _run_prep(h5ad: str, *, genes_csv: Path, perts_csv: Path, vcc_path: Path) -> dict[str, Any]:
    dry = [
        "vcc",
        "prep",
        h5ad,
        "-g",
        genes_csv.as_posix(),
        "--perts",
        perts_csv.as_posix(),
        "-o",
        vcc_path.as_posix(),
        "--dry-run",
        "--json",
    ]
    dry_proc = _command(dry)
    if dry_proc["exit_code"] != 0:
        return {"dry_run": dry_proc, "write": None, "exit_code": dry_proc["exit_code"]}
    write = [
        "vcc",
        "prep",
        h5ad,
        "-g",
        genes_csv.as_posix(),
        "--perts",
        perts_csv.as_posix(),
        "-o",
        vcc_path.as_posix(),
        "--force",
        "--json",
    ]
    write_proc = _command(write)
    return {"dry_run": dry_proc, "write": write_proc, "exit_code": write_proc["exit_code"]}


def _command(argv: list[str]) -> dict[str, Any]:
    started = time.perf_counter()
    proc = subprocess.run(argv, capture_output=True, text=True, check=False)
    return {
        "command": " ".join(argv),
        "exit_code": proc.returncode,
        "duration_s": round(time.perf_counter() - started, 3),
        "stdout": redact_local_paths(proc.stdout[-4000:]),
        "stderr": redact_local_paths(proc.stderr[-4000:]),
    }


def _read_bundle(bundle: Path) -> dict[str, Any]:
    if not bundle.is_dir():
        raise ContractError("control bundle directory is missing")
    gene_path = bundle / "gene_names.csv"
    pert_path = bundle / "pert_counts.csv"
    manifest_path = bundle / "manifest.json"
    if not gene_path.is_file() or not pert_path.is_file():
        raise ContractError("control bundle is missing gene_names.csv or pert_counts.csv")
    genes = _read_symbols(gene_path, _GENE_HEADERS)
    targets = _read_symbols(pert_path, _PERT_HEADERS)
    manifest = None
    contexts = None
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        if not isinstance(manifest, dict) or "contexts" not in manifest:
            raise ContractError("phase manifest is missing context labels")
        from vcc26.io.challenge_contract import context_labels

        contexts = context_labels(manifest)
    return {
        "manifest": manifest,
        "contexts": contexts,
        "genes": genes,
        "targets": targets,
        "gene_file_sha256": file_hash(gene_path),
        "pert_file_sha256": file_hash(pert_path),
        "gene_order_sha256": _symbol_hash(genes),
        "manifest_present": manifest is not None,
        "official_gene_file": file_hash(gene_path) == OFFICIAL_GENE_FILE_SHA256,
        "official_pert_file": file_hash(pert_path) == OFFICIAL_PERT_FILE_SHA256,
        "official_gene_order": _symbol_hash(genes) == OFFICIAL_GENE_ORDER_SHA256,
    }


def _require_official_tables(tables: dict[str, Any]) -> None:
    if not tables["official_gene_file"] or not tables["official_gene_order"]:
        raise DataError("gene_names.csv is not the C01 official axis")
    if not tables["official_pert_file"]:
        raise DataError("pert_counts.csv is not the C01 official panel")
    if len(tables["genes"]) != N_GENES or len(tables["targets"]) != N_TARGETS:
        raise DataError("official panel cardinality changed")


def _missing_inputs(bundle: Path, tables: dict[str, Any], allow_fixture: bool) -> list[str]:
    if allow_fixture:
        if tables["contexts"] is None:
            return ["manifest.json"]
        return [
            f"context_{context}.h5ad"
            for context in tables["contexts"]
            if not (bundle / f"context_{context}.h5ad").is_file()
        ]
    missing = [name for name in OFFICIAL_FILES if not (bundle / name).is_file()]
    return missing


def _cells_per_target(
    manifest: dict[str, Any] | None,
    requested: int | None,
    allow_fixture: bool,
) -> int:
    if requested is not None:
        if isinstance(requested, bool) or not isinstance(requested, int) or requested < 1:
            raise ContractError("cells_per_target must be a positive int")
        if requested > CELLS_PER_TARGET:
            raise ContractError("cells_per_target cannot exceed the official 400")
        return requested
    if manifest is not None and "cells_per_pert" in manifest:
        value = manifest["cells_per_pert"]
        if isinstance(value, int) and not isinstance(value, bool) and value > 0:
            return value
    if allow_fixture:
        raise ContractError("a fixture run must set cells_per_target")
    return CELLS_PER_TARGET


def _public_calibration(calibration: Any) -> dict[str, Any]:
    depths = calibration.library_sizes
    quantiles = np.quantile(depths.astype(np.float64), (0.1, 0.25, 0.5, 0.75, 0.9))
    return {
        "context": calibration.context,
        "n_cells": calibration.n_cells,
        "n_genes": len(calibration.genes),
        "counts_are_integers": calibration.counts_are_integers,
        "total_counts": calibration.total_counts,
        "fraction_zero": calibration.fraction_zero,
        "n_genes_never_detected": int(np.sum(calibration.gene_nnz == 0)),
        "n_positive_library_sizes": int(np.sum(depths > 0)),
        "library_size_quantiles": {
            f"q{quantile:g}": float(value)
            for quantile, value in zip((0.1, 0.25, 0.5, 0.75, 0.9), quantiles, strict=True)
        },
        "guide_field": calibration.guide_field,
        "n_guides": calibration.n_guides,
        "guide_median_depth_cv": calibration.guide_median_depth_cv,
        "dispersion": dispersion_summary(calibration),
        "depth_constant_20000": False,
    }


def _assert_champion_permissions(permissions: dict[str, Any]) -> None:
    if permissions["pie_enabled"] or permissions["retrieval_mode"] != "weights_only":
        raise ContractError("C06 does not promote PIE or retrieval")
    if permissions["decoder_mode"] != "distribution_faithful":
        raise ContractError("C06 keeps the distribution-faithful decoder")
    if permissions["ntc_mode"] != "fit_and_sample":
        raise ContractError("C06 samples from fitted NTC statistics and does not copy rows")
    if not permissions["forbid_literal_ntc_row_copy"]:
        raise ContractError("literal NTC row copying is forbidden")
    if not permissions["forbid_experimental_response_files_in_inference"]:
        raise ContractError("C06 inference cannot read experimental response files")


def _base_document(
    *,
    repo: Path,
    command: str,
    started: float,
    loaded: dict[str, Any],
    digest: str,
    tables: dict[str, Any],
    stage_a: dict[str, Any],
    permissions: dict[str, Any],
    seed: int,
    cells_per_target: int,
    watchdog: dict[str, Any],
    sealed_before: dict[str, str] | None,
    allow_fixture: bool,
) -> dict[str, Any]:
    return {
        "step": "C06",
        "status": "fail",
        "scientific_gate": "decoder_only",
        "official_metric": False,
        "official_scores_claimed": False,
        "official_six_metric_10x_flex": {name: None for name in _SIX},
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git": capture_git(repo),
        "environment": fingerprint(),
        "commands": [{"command": command, "exit_code": 0}],
        "seed": seed,
        "decoder_mode": permissions["decoder_mode"],
        "ntc_mode": permissions["ntc_mode"],
        "generator": "multinomial_empirical_library_size",
        "copies_ntc_rows": False,
        "w1_refit": False,
        "challengers_promoted": {
            "gwps": False,
            "depmap": False,
            "pie": False,
            "w2r": False,
            "h_mz": False,
        },
        "checkpoint": {
            "path": "checkpoints/c05/w1_dev_whole_context.npz",
            "weights_sha256": digest,
            "expected_weights_sha256": FROZEN_WEIGHTS_SHA256,
            "weights_match_frozen_c05": digest == FROZEN_WEIGHTS_SHA256,
            "format": loaded["format"],
            "fold_id": loaded["fold_id"],
            "lambda": loaded["lambda"],
            "n_stage_a_genes": len(loaded["genes"]),
            "n_training_targets": len(loaded["targets"]),
            "contains_perturbation_labels": False,
        },
        "stage_a": {
            "rule": (
                "Unseen official targets receive the training center on the shared "
                "response axis. Official genes outside that axis stay missing and are "
                "held at the context NTC rate before composition renormalization."
            ),
            "shared_profile": stage_a["shared_profile"],
            "max_abs_difference_across_targets": stage_a["max_abs_difference_across_targets"],
            "panel_training_overlap": stage_a["panel_training_overlap"],
            "all_targets_receive_center": stage_a["all_targets_receive_center"],
            "lambda": stage_a["lambda"],
            "shrunk_coefficient_max_abs": stage_a["shrunk_coefficient_max_abs"],
            "center": stage_a["summary"],
            "biological_zero_shot": (
                "lambda is 1 and the official panel does not overlap essential training, "
                "so every panel target is the same training-center response"
            ),
        },
        "bundle": {
            "alias": "${VCC_DATA_ROOT}",
            "manifest_present": tables["manifest_present"],
            "contexts": None if tables["contexts"] is None else list(tables["contexts"]),
            "context_label_source": "phase_manifest" if tables["manifest_present"] else "absent",
            "n_genes": len(tables["genes"]),
            "n_targets": len(tables["targets"]),
            "gene_file_sha256": tables["gene_file_sha256"],
            "gene_order_sha256": tables["gene_order_sha256"],
            "pert_file_sha256": tables["pert_file_sha256"],
            "official_gene_order": tables["official_gene_order"],
            "official_pert_file": tables["official_pert_file"],
            "cells_per_target": cells_per_target,
        },
        "sealed": {
            "opened_for_selection": False,
            "response_labels_read": False,
            "verified": sealed_before is not None,
            "allow_fixture": allow_fixture,
        },
        "watchdog": {
            "memory_total_bytes": watchdog.get("memory_total_bytes"),
            "memory_available_bytes": watchdog.get("memory_available_bytes"),
            "warnings": watchdog.get("warnings"),
        },
        "limitations": [
            "W1 was not refit. Lambda remains the C05 training-fold selection.",
            "Every official panel target receives the same training-center log2 fold-change.",
            "Genes outside the 7,226-gene axis are not assigned a zero log2 fold-change.",
            "Library size is the measured per-context depth multiset, not a constant 20,000.",
            "The multinomial matches that depth. NB dispersion is measured and not used to sample.",
            "No official PDS, EXPR, JAC, NMAE, FID, or REACH value is computed or claimed.",
            "GWPS, DepMap, PIE, and W2-R are not promoted.",
        ],
    }


def _failure(
    *,
    repo: Path,
    command: str,
    started: float,
    exc: VCCError,
    allow_fixture: bool,
) -> dict[str, Any]:
    return {
        "step": "C06",
        "status": "fail",
        "scientific_gate": "decoder_only",
        "official_metric": False,
        "official_scores_claimed": False,
        "official_six_metric_10x_flex": {name: None for name in _SIX},
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git": capture_git(repo),
        "environment": fingerprint(),
        "commands": [{"command": command, "exit_code": 1}],
        "allow_fixture": allow_fixture,
        "error": redact_local_paths(str(exc)),
        "packaging_blocker": redact_local_paths(str(exc)),
        "count_distribution_blocker": None,
        "ready_for_c07": False,
        "ready_for_c08": False,
        "w1_refit": False,
        "challengers_promoted": {
            "gwps": False,
            "depmap": False,
            "pie": False,
            "w2r": False,
            "h_mz": False,
        },
        "duration_s": round(time.perf_counter() - started, 3),
        "resources": {
            "peak_rss_bytes": peak_rss_bytes(),
            "duration_s": round(time.perf_counter() - started, 3),
            "gpu_hours": 0,
            "gpu_used": False,
            "cost_usd": 0,
        },
        "next_step": "Fix the C06 contract error and rerun. Do not refit W1.",
    }


def _preservation(
    checkpoint_path: Path,
    checkpoint_before: str | None,
    family_path: Path,
    family_before: str | None,
    sidecar_path: Path,
    sidecar_before: str | None,
    processed_dir: Path,
    sealed_before: dict[str, str] | None,
    *,
    allow_fixture: bool,
) -> dict[str, Any]:
    checkpoint_after = _existing_hash(checkpoint_path)
    family_after = _existing_hash(family_path)
    sidecar_after = _existing_hash(sidecar_path)
    sealed_after = None
    sealed_match = None
    if sealed_before is not None and not allow_fixture:
        sealed_after = _verify_frozen(processed_dir)
        sealed_match = sealed_after == sealed_before
    return {
        "checkpoint_sha256_before": checkpoint_before,
        "checkpoint_sha256_after": checkpoint_after,
        "checkpoint_changed": checkpoint_before != checkpoint_after,
        "family_checkpoint_sha256_before": family_before,
        "family_checkpoint_sha256_after": family_after,
        "family_checkpoint_changed": family_before != family_after,
        "sidecar_sha256_before": sidecar_before,
        "sidecar_sha256_after": sidecar_after,
        "sidecar_changed": sidecar_before != sidecar_after,
        "sealed_hashes_match": sealed_match,
        "w1_refit": False,
    }


def _existing_hash(path: Path) -> str | None:
    if not path.is_file():
        return None
    return file_hash(path)


def _finish(document: dict[str, Any], started: float) -> None:
    duration = round(time.perf_counter() - started, 3)
    document["duration_s"] = duration
    document["resources"] = {
        "peak_rss_bytes": peak_rss_bytes(),
        "duration_s": duration,
        "gpu_hours": 0,
        "gpu_used": False,
        "cost_usd": 0,
    }
    if document["commands"]:
        document["commands"][0]["exit_code"] = 0 if document["status"] == "pass" else 1


def _read_symbols(path: Path, header_names: frozenset[str]) -> list[str]:
    symbols: list[str] = []
    for index, line in enumerate(path.read_text(encoding="utf-8").splitlines()):
        if not line.strip():
            continue
        cell = line.split(",")[0].strip()
        if index == 0 and cell.casefold() in header_names:
            continue
        if cell:
            symbols.append(cell)
    if not symbols:
        raise ContractError(f"{path.name} has no symbols")
    if len(set(symbols)) != len(symbols):
        raise ContractError(f"{path.name} has a duplicate symbol")
    return symbols


def _alias(path: Path | str) -> str:
    text = path.as_posix() if isinstance(path, Path) else path
    marker = "/predictions/"
    if marker in text:
        return "predictions/" + text.split(marker, 1)[1]
    return Path(text).name


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, (np.floating, float)):
        number = float(value)
        if not math.isfinite(number):
            return None
        return number
    if isinstance(value, Path):
        return _alias(value)
    return value


def default_bundle() -> Path:
    env = os.environ.get("VCC_DATA_ROOT")
    if env:
        return Path(env)
    return Path("/workspace/vcc-data")
