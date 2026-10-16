"""End-to-end tiny fixture. Training writes coefficients; inference reads them."""

from __future__ import annotations

import hashlib
import time
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

import numpy as np

from vcc26.compliance.permissions import CONSERVATIVE_DEFAULTS
from vcc26.contracts import TrainingArtifactManifest
from vcc26.environment import apply_local_thread_caps
from vcc26.errors import ContractError
from vcc26.fixture.spec import (
    TINY_CELLS_PER_TARGET,
    TINY_CONTEXTS,
    TINY_CONTROLS_PER_CONTEXT,
    TINY_FOLD,
    TINY_N_GENES,
    TINY_NAME,
    TINY_ORIGIN,
    TINY_SEED,
    TINY_TARGETS,
    predicted_cells,
    tiny_genes,
)
from vcc26.inference.leakage import fresh_interpreter_proof, static_inference_graph
from vcc26.inference.memory import (
    fixture_density_estimate,
    peak_rss_bytes,
    reclaimable_bytes,
    vcc_sample_decision,
)
from vcc26.inference.stage import run_inference
from vcc26.io.controls import LOCAL_RAM_LIMIT_BYTES, write_public_json
from vcc26.io.csr_writer import stack_shards
from vcc26.model.coefficient_io import CANARY
from vcc26.model.mock_fit import (
    coefficient_document,
    fit_mock,
    label_document,
    public_control_summary,
)
from vcc26.train_labels.synthetic import build_synthetic_training

CORRELATION_FLOOR = 0.85


def run_tiny_smoke(
    *,
    out_dir: Path,
    seed: int = TINY_SEED,
    out_label: str = "artifacts/fixtures/tiny",
    available_bytes: int | None = None,
    ram_limit_bytes: int = LOCAL_RAM_LIMIT_BYTES,
    sample_runner: Callable[[], Mapping[str, Any]] | None = None,
    measure_available: bool = False,
) -> dict[str, Any]:
    apply_local_thread_caps()
    started = time.perf_counter()
    if available_bytes is None and measure_available:
        available_bytes = reclaimable_bytes()
    bundle = build_synthetic_training(seed)
    fitted = fit_mock(bundle)
    controls = {context: counts.copy() for context, counts in bundle.control_counts.items()}
    published = publish_training(bundle, fitted, out_dir)
    del bundle
    del fitted
    infer_inputs = out_dir / "inference_inputs"
    first = run_inference(
        coefficients_path=infer_inputs / "coefficients.json",
        control_summary_path=infer_inputs / "control_summary.json",
        shard_dir=out_dir / "run_a" / "shards",
        out_h5ad=out_dir / "run_a" / "prediction.h5ad",
        seed=seed,
    )
    second = run_inference(
        coefficients_path=infer_inputs / "coefficients.json",
        control_summary_path=infer_inputs / "control_summary.json",
        shard_dir=out_dir / "run_b" / "shards",
        out_h5ad=out_dir / "run_b" / "prediction.h5ad",
        seed=seed,
    )
    if second["n_obs"] != first["n_obs"] or second["weights_sha256"] != first["weights_sha256"]:
        raise ContractError("the seeded rerun did not reuse the same inference result shape")
    matrix, obs, genes = stack_shards(
        out_dir / "run_a" / "shards",
        contexts=TINY_CONTEXTS,
        targets=TINY_TARGETS,
    )
    signature_a = _shard_signature(out_dir / "run_a" / "shards")
    signature_b = _shard_signature(out_dir / "run_b" / "shards")
    reproducible = signature_a == signature_b
    copied = _copied_control_rows(controls, matrix, obs["context"].tolist())
    depths = np.asarray(matrix.sum(axis=1)).ravel()
    estimate = fixture_density_estimate(
        nnz=int(matrix.nnz),
        n_cells=int(matrix.shape[0]),
        n_genes=int(matrix.shape[1]),
        ram_limit_bytes=ram_limit_bytes,
    )
    sample = dict(
        vcc_sample_decision(
            available_bytes=available_bytes,
            ram_limit_bytes=ram_limit_bytes,
        )
    )
    if sample["memory_permits"] and sample_runner is not None:
        outcome = dict(sample_runner())
        sample["ran"] = bool(outcome.get("ran", True))
        sample["exit_code"] = outcome.get("exit_code")
    sample["trained"] = False
    sample["competitive"] = False
    sample["claimed_as_submission"] = False
    static_proof = static_inference_graph()
    fresh_proof = fresh_interpreter_proof()
    canary_clear = _canary_absent(infer_inputs, out_dir / "run_a", out_dir / "run_b")
    correlation = float(first["control_relative_mean_correlation_min"])
    variation = first["variation"]
    warnings: list[str] = []
    if estimate["warning"]:
        warnings.append(str(estimate["warning"]))
    if not sample["ran"]:
        warnings.append(
            "vcc sample was not generated; it is an official CLI smoke, not a trained model"
        )
    failures: list[str] = []
    if not reproducible:
        failures.append("rerunning the same seed changed the count shards")
    if not variation["varies_by_context"] or not variation["varies_by_target"]:
        failures.append("mock response does not vary by both context and target")
    if not math_ok(correlation):
        failures.append("control-relative mean correlation is not finite")
    elif correlation < CORRELATION_FLOOR:
        failures.append("decoded counts are not coherent with the control-relative mean")
    if copied != 0:
        failures.append("decoded rows copied synthetic control rows")
    if not static_proof["passed"] or not fresh_proof["passed"] or not canary_clear:
        failures.append("training labels are reachable from the inference path")
    if matrix.shape != (predicted_cells(), TINY_N_GENES):
        failures.append("fixture matrix shape drifted")
    if genes != tiny_genes():
        failures.append("var axis does not match the fixture gene order")
    status = "pass" if not failures else "fail"
    return {
        "step": "C02",
        "kind": "engineering_fixture_health",
        "status": status,
        "official_submission": False,
        "scores_computed": False,
        "fixture": {
            "name": TINY_NAME,
            "contexts": list(TINY_CONTEXTS),
            "targets": list(TINY_TARGETS),
            "n_genes": TINY_N_GENES,
            "controls_per_context": TINY_CONTROLS_PER_CONTEXT,
            "cells_per_target": TINY_CELLS_PER_TARGET,
            "predicted_cells": predicted_cells(),
            "context_order_source": "fixture_spec",
            "gene_axis_head": list(tiny_genes()[:2]),
        },
        "seed": seed,
        "reproducible": reproducible,
        "shard_sha256": signature_a,
        "matrix": {
            "n_obs": int(matrix.shape[0]),
            "n_vars": int(matrix.shape[1]),
            "nnz": int(matrix.nnz),
            "density": float(matrix.nnz / (matrix.shape[0] * matrix.shape[1])),
            "total_counts": int(matrix.sum()),
            "stored_zeros": int(np.count_nonzero(matrix.data == 0)) if matrix.data.size else 0,
            "dtype": "int32",
            "h5ad_dtype": first["stored_dtype"],
            "obs_columns": list(first["obs_columns"]),
            "var_matches_spec": genes == tiny_genes(),
            "context_order": list(first["context_order"]),
            "depth_min": int(depths.min()),
            "depth_max": int(depths.max()),
            "depth_median": float(np.median(depths)),
        },
        "predictor": {
            "family": "ridge",
            "alpha": 0.01,
            "varies_by_context": bool(variation["varies_by_context"]),
            "varies_by_target": bool(variation["varies_by_target"]),
            "max_abs_context_delta": float(variation["max_abs_context_delta"]),
            "max_abs_target_delta": float(variation["max_abs_target_delta"]),
            "contains_perturbation_labels": False,
            "weights_sha256": published["weights_sha256"],
            "artifact_id": published["artifact_id"],
        },
        "decoder": {
            "mode": "distribution_faithful",
            "ntc_mode": "fit_and_sample",
            "sampling": "multinomial",
            "fresh_samples": copied == 0,
            "copied_control_rows": copied,
            "control_relative_mean_correlation_min": correlation,
        },
        "leakage": {
            "static": static_proof,
            "fresh_interpreter": fresh_proof,
            "canary_absent_from_inference_outputs": canary_clear,
            "inference_accepts_perturbation_labels": False,
        },
        "memory": estimate,
        "vcc_sample": sample,
        "warnings": warnings,
        "failures": failures,
        "out_label": out_label,
        "duration_s": round(time.perf_counter() - started, 3),
        "peak_rss_bytes": peak_rss_bytes(),
        "input_data_origin": TINY_ORIGIN,
        "fold_ids": [TINY_FOLD],
    }


def publish_training(bundle: Any, fitted: Any, out_dir: Path) -> dict[str, Any]:
    train_dir = out_dir / "train"
    infer_dir = out_dir / "inference_inputs"
    train_dir.mkdir(parents=True, exist_ok=True)
    infer_dir.mkdir(parents=True, exist_ok=True)
    coefficients = coefficient_document(fitted)
    summary = public_control_summary(bundle)
    labels = label_document(bundle)
    write_public_json(train_dir / "coefficients.json", coefficients)
    write_public_json(train_dir / "training_labels.json", labels)
    write_public_json(infer_dir / "coefficients.json", coefficients)
    write_public_json(infer_dir / "control_summary.json", summary)
    manifest = TrainingArtifactManifest(
        artifact_id="fixture-tiny-mock-ridge",
        seed=bundle.seed,
        input_data_origin=TINY_ORIGIN,
        fold_ids=(TINY_FOLD,),
        training_inputs=("experimental_perturbation_response",),
        inference_inputs=(
            "frozen_model_weights",
            "official_control_features",
            "licensed_target_features",
            "phase_manifest",
        ),
        weights_sha256=coefficients["weights_sha256"],
        permissions=dict(CONSERVATIVE_DEFAULTS),
    )
    write_public_json(
        train_dir / "training_manifest.json",
        {
            "artifact_id": manifest.artifact_id,
            "seed": manifest.seed,
            "input_data_origin": manifest.input_data_origin,
            "fold_ids": list(manifest.fold_ids),
            "training_inputs": list(manifest.training_inputs),
            "inference_inputs": list(manifest.inference_inputs),
            "weights_sha256": manifest.weights_sha256,
            "contains_perturbation_labels": False,
        },
    )
    return {
        "weights_sha256": manifest.weights_sha256,
        "artifact_id": manifest.artifact_id,
    }


def _shard_signature(directory: Path) -> str:
    digest = hashlib.sha256()
    paths = sorted(directory.glob("shard_*.npz"))
    if len(paths) != len(TINY_CONTEXTS) * len(TINY_TARGETS):
        raise ContractError("shard count does not match the fixture tasks")
    for path in paths:
        digest.update(path.name.encode("utf-8"))
        digest.update(path.read_bytes())
        digest.update(path.with_suffix(".json").read_bytes())
    return digest.hexdigest()


def _copied_control_rows(
    controls: Mapping[str, np.ndarray],
    matrix: Any,
    contexts: list[str],
) -> int:
    if matrix.shape[0] * matrix.shape[1] > 4096:
        raise ContractError("refusing to densify a matrix above the fixture overlap cap")
    dense = np.asarray(matrix.toarray(), dtype=np.int32)
    copied = 0
    for index, context in enumerate(contexts):
        row = dense[index]
        block = np.asarray(controls[context], dtype=np.int32)
        if any(np.array_equal(row, control) for control in block):
            copied += 1
    return copied


def _canary_absent(*paths: Path) -> bool:
    token = CANARY.encode("utf-8")
    for path in paths:
        files = [path] if path.is_file() else list(path.rglob("*"))
        for file_path in files:
            if file_path.is_file() and token in file_path.read_bytes():
                return False
    return True


def math_ok(value: float) -> bool:
    return value == value and value not in {float("inf"), float("-inf")}
