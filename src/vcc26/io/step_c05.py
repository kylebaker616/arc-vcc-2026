"""C05 essential-only W1 fit, Jiang A549 proxy scores, and the C04B grouping audit.

Sealed Jiang response files are byte-hashed and never parsed. GWPS is not an
input to the baseline fit.
"""

from __future__ import annotations

import csv
import json
import subprocess
import time
from pathlib import Path
from typing import Any

import numpy as np

from vcc26.compliance.permissions import load_permissions
from vcc26.contracts import TrainingArtifactManifest
from vcc26.data.gwps import assert_not_sealed, read_official_symbols
from vcc26.data.gwps_profiles import gwps_profiles_for_targets, profile_set_from_npz
from vcc26.data.hashing import file_hash
from vcc26.data.programs import N_COMPONENTS
from vcc26.data.retrieval_compare import ProfileSet, source_only_loo
from vcc26.environment import fingerprint
from vcc26.errors import DataError
from vcc26.inference.memory import peak_rss_bytes
from vcc26.io.controls import write_public_json
from vcc26.io.step_c01 import capture_git
from vcc26.model.diagnostics import evaluate_models
from vcc26.model.w1 import (
    SEED,
    ContextMatrix,
    fit_essential_baselines,
    interpret_registered_gwps,
    load_w1_checkpoint,
    predict_checkpoint,
    save_w1_checkpoint,
)

FAMILY_TARGETS = ("METTL16", "TFB1M", "TFB2M")
SEEN_EXPECTED = 42
UNSEEN_EXPECTED = 176
SEALED_MANIFEST_SHA256 = "780163a4e2b4d46f75b92fe8011eae612e108632a6fb7025bff17dddde25f0f7"
SEALED_CONTENT_SHA256 = "a2bb07191a1563e51e0b6f2ca10f446cca55aae8ed51ec20da4ab294741cf700"
PANEL_SHA256 = "f57edd7b912ebd718efc7ee9d0f334772513e7cc418d133ce525470e373b3276"
GWPS_SHA256 = "7cec96b3b76169abbf6b6ab9d10bf00d71d942d89e63292351f745e130b154db"
_PRIVATE_ROW_KEYS = ("residual_prediction", "residual_truth", "mask")
_OPEN_NPZ = {
    "replogle_k562_essential": "replogle_k562_essential.logfc.npz",
    "replogle_rpe1_essential": "replogle_rpe1_essential.logfc.npz",
    "jiang_a549": "jiang_a549.logfc.npz",
}
_FROZEN_HASHES = {
    "replogle_k562_essential.logfc.npz": (
        "7a31969b3ed2ce6e0a79116cceb4c7821713f413d1e7a448725236e2b3f43a64"
    ),
    "replogle_rpe1_essential.logfc.npz": (
        "7a0554f7ac97f5a7a5d4f8b6de553d70173ee90bff8f350609191c565dbef1f9"
    ),
    "jiang_a549.logfc.npz": (
        "f507a07207924a263471a442cc1f9a0078ac4e531a6f087e3e87b569af2bf94e"
    ),
    "replogle_k562_essential.obs.parquet": (
        "1deaaaa75b16cedd1648fef726009ad80a0f9cf0ad97031a88b28f900a6452b5"
    ),
    "replogle_rpe1_essential.obs.parquet": (
        "b6c5eb49b79a661af214e21492f4732a19e9b663683845079e54b442cbcd3747"
    ),
    "jiang_a549.obs.parquet": (
        "f9911a2c4a7bb8d36f0eae5ffe7d3f72e55a45a6321a769e9877bb2cc540c95b"
    ),
    "projection_dev_whole_context.npz": (
        "e701ea29ed1d0bb4b53c8d61496cad5c2418dbacceabcdefaa504804a05fcc53"
    ),
    "projection_dev_never_trained_target.npz": (
        "9999815f9f547769e4b4b2a5e8cf878ae8b4288cb550c52e407264ceb83bef27"
    ),
    "sealed_fold.json": SEALED_MANIFEST_SHA256,
    "jiang_bxpc3.logfc.npz": (
        "f8a74a17b6088f5647dbc584e7ff4bec79f32c1ae05c073380e923c2bed433f2"
    ),
    "jiang_hap1.logfc.npz": (
        "35da821e76f593600fe76396709c3ab7208e6400c3484cdf7494db5b472cd502"
    ),
    "jiang_ht29.logfc.npz": (
        "03b19cfc039130454671e9196be3459644e6cf515917a7ccea1cbc8b9711ea12"
    ),
    "jiang_mcf7.logfc.npz": (
        "02017c06194c01668ac85031e7b63210f00e0acf266bc98e6993c635348fd1fa"
    ),
    "jiang_k562.logfc.npz": (
        "c5908cd5fc72a038403c768001ea5b7d66d039d1703963fec27a7175bbe69943"
    ),
}


def frozen_byte_hash(path: Path) -> str:
    """Hash file bytes. This does not parse NPZ or JSON contents."""

    return file_hash(path)


def write_c05(
    step_out: Path,
    *,
    repo: Path,
    processed_dir: Path,
    checkpoint_dir: Path,
    report_dir: Path,
    gwps_path: Path | None,
    panel_path: Path | None,
    command: str,
) -> dict[str, Any]:
    started = time.perf_counter()
    _assert_checkpoint_dir(checkpoint_dir)
    before = _verify_frozen(processed_dir)
    profiles = [
        _load_open_context(processed_dir, "replogle_k562_essential"),
        _load_open_context(processed_dir, "replogle_rpe1_essential"),
    ]
    development = _load_open_context(processed_dir, "jiang_a549")
    projection = _load_projection(processed_dir / "projection_dev_whole_context.npz")
    _assert_projection_contexts(projection["row_contexts"])
    if projection["loadings"].shape[1] != N_COMPONENTS:
        raise DataError("frozen projection component count is not 16")
    fit = fit_essential_baselines(
        profiles,
        center=projection["center"],
        loadings=projection["loadings"],
        genes=projection["genes"],
    )
    train_targets = set(fit["models"]["W1"].targets)
    seen = [target for target in development.targets if target in train_targets]
    unseen = [target for target in development.targets if target not in train_targets]
    if len(seen) != SEEN_EXPECTED or len(unseen) != UNSEEN_EXPECTED:
        raise DataError(
            f"Jiang A549 split is {len(seen)} seen and {len(unseen)} unseen, not 42 and 176"
        )
    # Lambda 0 is a sensitivity, not a second selection. Development labels do not choose it.
    fit["models"]["B2_lambda0"] = fit["models"]["B2"].retuned(0.0, "B2_lambda0")
    fit["models"]["W1_lambda0"] = fit["models"]["W1"].retuned(0.0, "W1_lambda0")
    evaluation = evaluate_models(
        fit["models"],
        development,
        train_targets=train_targets,
        template_genes=projection["genes"],
        template=projection["center"],
        model_names=(
            "B0",
            "B1",
            "B2",
            "B3",
            "W1",
            "B2_lambda0",
            "W1_lambda0",
        ),
    )
    family = _family_fold(profiles, processed_dir)
    checkpoint_path = checkpoint_dir / "w1_dev_whole_context.npz"
    checkpoint = save_w1_checkpoint(
        checkpoint_path,
        model=fit["models"]["W1"],
        loadings=projection["loadings"],
        coefficients=fit["coefficients"],
        coefficient_targets=fit["coefficient_targets"],
        seed=SEED,
        fold_id="dev_whole_context",
    )
    family_path = checkpoint_dir / "w1_dev_never_trained_target.npz"
    family_checkpoint = save_w1_checkpoint(
        family_path,
        model=family["models"]["W1"],
        loadings=family["loadings"],
        coefficients=family["coefficients"],
        coefficient_targets=family["coefficient_targets"],
        seed=SEED,
        fold_id="dev_never_trained_target",
    )
    reloaded = load_w1_checkpoint(checkpoint_path)
    probe_target = fit["coefficient_targets"][0]
    direct = fit["models"]["W1"].predict(probe_target)
    restored = predict_checkpoint(reloaded, [probe_target])[0]
    if not np.allclose(direct, restored):
        raise DataError("reloaded W1 checkpoint does not reproduce the fitted prediction")
    if reloaded["contains_perturbation_labels"]:
        raise DataError("W1 checkpoint claims to contain perturbation labels")
    panel = _panel_overlap(panel_path, train_targets)
    audit = _gwps_audit(repo, gwps_path, profiles)
    after = _verify_frozen(processed_dir)
    if before != after:
        raise DataError("C04 hashes changed while C05 was fitting")
    _write_tables(report_dir, evaluation, fit, seen, unseen, family)
    manifest = _artifact_manifest(repo, checkpoint)
    document = _document(
        repo=repo,
        command=command,
        started=started,
        fit=fit,
        evaluation=evaluation,
        family=family,
        checkpoint=checkpoint,
        family_checkpoint=family_checkpoint,
        checkpoint_dir=checkpoint_dir,
        seen=seen,
        unseen=unseen,
        panel=panel,
        audit=audit,
        manifest=manifest,
        probe_target=probe_target,
    )
    write_public_json(step_out, document)
    _write_checkpoint_sidecar(checkpoint_dir / "w1_dev_whole_context.json", document)
    return document


def _family_fold(profiles: list[ContextMatrix], processed_dir: Path) -> dict[str, Any]:
    excluded = frozenset(FAMILY_TARGETS)
    reduced = [_without_targets(profile, excluded) for profile in profiles]
    projection = _load_projection(processed_dir / "projection_dev_never_trained_target.npz")
    leaked = sorted(set(projection["row_targets"]) & excluded)
    if leaked:
        raise DataError(f"never-trained projection contains excluded targets {leaked}")
    fit = fit_essential_baselines(
        reduced,
        center=projection["center"],
        loadings=projection["loadings"],
        genes=projection["genes"],
    )
    if excluded & set(fit["models"]["W1"].targets):
        raise DataError("family-blocked targets entered the W1 coefficient table")
    per_context = []
    for profile in profiles:
        held = _only_targets(profile, excluded)
        scored = evaluate_models(
            fit["models"],
            held,
            train_targets=set(fit["models"]["W1"].targets),
            template_genes=projection["genes"],
            template=projection["center"],
            proxy="replogle_cpm_log2fc_family_blocked_targets",
            n_bootstrap=0,
        )
        w1 = _summary(scored, "W1", "unseen")
        present = [target for target in FAMILY_TARGETS if target in profile.targets]
        absent = [target for target in FAMILY_TARGETS if target not in profile.targets]
        per_context.append(
            {
                "context_id": profile.context_id,
                "targets_scored": present,
                "targets_absent": absent,
                "n_targets": w1["n_targets"],
                "response_pearson_mean": w1["response_pearson_mean"],
                "residual_pearson_mean": w1["residual_pearson_mean"],
                "sign_agreement_mean": w1["sign_agreement_mean"],
                "residual_cosine_mean": w1["residual_cosine_mean"],
                "official_metric": False,
                "underpowered": True,
            }
        )
    return {
        "models": fit["models"],
        "loadings": projection["loadings"],
        "coefficients": fit["coefficients"],
        "coefficient_targets": fit["coefficient_targets"],
        "program_lambda": fit["program_lambda"]["lambda"],
        "targets": list(FAMILY_TARGETS),
        "family": "7BS N6-adenosine DNA/RNA methyltransferases",
        "per_context": per_context,
        "n_targets": len(FAMILY_TARGETS),
        "underpowered": True,
        "official_metric": False,
        "labels_used_in_fit": False,
    }


def _gwps_audit(
    repo: Path,
    gwps_path: Path | None,
    profiles: list[ContextMatrix],
) -> dict[str, Any]:
    registered = json.loads((repo / "reports/steps/C04B.json").read_text(encoding="utf-8"))
    comparison = registered["comparison"]
    published_loo = float(comparison["gwps_retrieval"]["loo_mean_residual_pearson"])
    magnitude_essential = float(comparison["magnitude_pearson_essential"])
    magnitude_gwps = float(comparison["magnitude_pearson_gwps"])
    base = {
        "c04b_status": registered["status"],
        "c04b_decision_not_rewritten": registered["decision"],
        "published_source_only_loo": published_loo,
        "published_magnitude_pearson_essential": magnitude_essential,
        "published_magnitude_pearson_gwps": magnitude_gwps,
        "magnitude_worsened_in_c04b": magnitude_gwps < magnitude_essential,
        "w1_refit": False,
    }
    if gwps_path is None or not gwps_path.is_file():
        decision = interpret_registered_gwps(
            magnitude_essential=magnitude_essential,
            magnitude_gwps=magnitude_gwps,
            published_loo=published_loo,
            corrected_loo=None,
            ungrouped_loo=None,
        )
        return {
            **base,
            "status": "BLOCKED",
            "reason": "K562 GWPS file is not available for the grouping audit",
            "promotion": decision,
        }
    digest = frozen_byte_hash(gwps_path)
    if digest != GWPS_SHA256:
        raise DataError("K562 GWPS sha256 does not match the C04B file")
    donors = [_profile_from_matrix(profile) for profile in profiles]
    needed: set[str] = set()
    for donor in donors:
        needed.update(donor.targets)
    gwps, load_meta = gwps_profiles_for_targets(gwps_path, needed)
    ungrouped = source_only_loo(
        donors, gwps=gwps, alpha=1.0, lam=0.0, group_same_cell_line=False
    )
    grouped = source_only_loo(
        donors, gwps=gwps, alpha=1.0, lam=0.0, group_same_cell_line=True
    )
    essential = source_only_loo(
        donors, gwps=None, alpha=0.0, lam=0.0, group_same_cell_line=False
    )
    decision = interpret_registered_gwps(
        magnitude_essential=magnitude_essential,
        magnitude_gwps=magnitude_gwps,
        published_loo=published_loo,
        corrected_loo=grouped["mean_residual_pearson"],
        ungrouped_loo=ungrouped["mean_residual_pearson"],
    )
    return {
        **base,
        "status": "measured",
        "gwps_sha256": digest,
        "gwps_load": load_meta,
        "protocol": (
            "alpha=1, lambda=0, template from the essential donor that remains. "
            "Grouped K562 holdout drops both K562 essential and K562 genome-wide."
        ),
        "essential_only_ungrouped": essential,
        "published_protocol_ungrouped": ungrouped,
        "grouped_k562_protocol": grouped,
        "published_loo_abs_delta": (
            None
            if ungrouped["mean_residual_pearson"] is None
            else abs(float(ungrouped["mean_residual_pearson"]) - published_loo)
        ),
        "promotion": decision,
        "development_labels_used": False,
        "sealed_contexts_opened": False,
    }


def _document(
    *,
    repo: Path,
    command: str,
    started: float,
    fit: dict[str, Any],
    evaluation: dict[str, Any],
    family: dict[str, Any],
    checkpoint: dict[str, Any],
    family_checkpoint: dict[str, Any],
    checkpoint_dir: Path,
    seen: list[str],
    unseen: list[str],
    panel: dict[str, Any],
    audit: dict[str, Any],
    manifest: TrainingArtifactManifest,
    probe_target: str,
) -> dict[str, Any]:
    duration = time.perf_counter() - started
    w1_seen = _summary(evaluation, "W1", "seen")
    w1_unseen = _summary(evaluation, "W1", "unseen")
    ignored = _git_ignored(repo, checkpoint_dir / "w1_dev_whole_context.npz")
    promotion = audit["promotion"]
    limitations = [
        "W1 is fit on Replogle K562 essential and RPE1 essential CPM log2 fold changes only.",
        "Jiang A549 is a 218-target Mixscale proxy, not the official 300-target 10x Flex score.",
        "Official PDS, EXPR, JAC, NMAE, FID, and REACH are null: no Flex counts or anchors.",
        "DepMap functional features are not joined, so H-ID and H-MZ were not fit.",
        "PIE stays deferred. The count decoder was not called.",
        "The family block has three targets and is underpowered.",
        "GWPS is a registered challenger and was not used in the W1 checkpoint.",
        "Sealed Jiang contexts were byte-hashed only.",
    ]
    return {
        "step": "C05",
        "status": "pass",
        "scientific_gate": "proxy_only",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git": capture_git(repo),
        "environment": fingerprint(),
        "commands": [{"command": command, "exit_code": 0}],
        "seed": SEED,
        "n_components": N_COMPONENTS,
        "fold_id": "dev_whole_context",
        "training_contexts": ["replogle_k562_essential", "replogle_rpe1_essential"],
        "development_context": "jiang_a549",
        "development_labels_used_in_fit": False,
        "development_scores_did_not_select_the_checkpoint": True,
        "gwps_in_baseline_fit": False,
        "w1_is_b3": True,
        "selected_lambda_collapses_target_signatures": fit["program_lambda"]["lambda"] == 1.0,
        "reading": _reading(fit, evaluation),
        "lambda_selection": {
            "objective": "leave_one_training_context_out_mse",
            "gene_b2": _public_lambda(fit["gene_lambda"]),
            "program_w1": _public_lambda(fit["program_lambda"]),
            "context_coefficient_for_unseen_context": 0,
            "interaction_for_unseen_context": 0,
        },
        "seen_unseen": {
            "seen": SEEN_EXPECTED,
            "unseen": UNSEEN_EXPECTED,
            "seen_targets": seen,
            "unseen_targets": unseen,
            "definition": "seen means the target is in the essential K562 or RPE1 training set",
        },
        "official_six_metric_10x_flex": evaluation["official_six_metric_10x_flex"],
        "proxy_evaluation": {
            "official_metric": False,
            "proxy": evaluation["proxy"],
            "scale_comparable": False,
            "template": evaluation["template"],
            "summaries": evaluation["summaries"],
            "examples": _examples(evaluation),
        },
        "family_block": {
            "family": family["family"],
            "targets": family["targets"],
            "program_lambda": family["program_lambda"],
            "per_context": family["per_context"],
            "underpowered": True,
            "official_metric": False,
            "labels_used_in_fit": False,
        },
        "checkpoint": {
            **{key: value for key, value in checkpoint.items() if key != "path"},
            "path": "checkpoints/c05/w1_dev_whole_context.npz",
            "absolute_on_workspace": str(checkpoint_dir.resolve()).startswith("/workspace/"),
            "git_ignored": ignored,
            "probe_target": probe_target,
            "contains_perturbation_labels": False,
        },
        "family_checkpoint": {
            "path": "checkpoints/c05/w1_dev_never_trained_target.npz",
            "weights_sha256": family_checkpoint["weights_sha256"],
            "lambda": family_checkpoint["lambda"],
            "n_targets": family_checkpoint["n_targets"],
            "role": "diagnostic_not_the_submission_checkpoint",
        },
        "artifact_manifest": {
            "artifact_id": manifest.artifact_id,
            "seed": manifest.seed,
            "input_data_origin": manifest.input_data_origin,
            "fold_ids": list(manifest.fold_ids),
            "training_inputs": list(manifest.training_inputs),
            "inference_inputs": list(manifest.inference_inputs),
            "weights_sha256": manifest.weights_sha256,
        },
        "panel_overlap": panel,
        "c04b_grouping_audit": audit,
        "gwps_challenger": promotion,
        "deferred": {
            "H-ID": "DEFER",
            "H-MZ": "BLOCKED",
            "H-CAL": "DEFER",
            "H-AMP": "DEFER",
            "H-DE": "DEFER",
            "W2-R": "DEFER",
            "PIE": "DEFER",
            "C04R": "BLOCKED",
            "efficacy_head": "preregistered_gate_02_not_fit",
            "gwps_w1": "registered_not_promoted",
        },
        "sealed": {
            "contexts": ["jiang_bxpc3", "jiang_hap1", "jiang_ht29", "jiang_mcf7"],
            "opened_for_selection": False,
            "response_labels_read": False,
            "manifest_sha256": SEALED_MANIFEST_SHA256,
            "content_sha256": SEALED_CONTENT_SHA256,
            "manifest_byte_hash_matches": True,
        },
        "decoder_invoked": False,
        "c04_tables_rewritten": False,
        "limitations": limitations,
        "blockers": _blockers(audit),
        "duration_s": round(duration, 3),
        "resources": {
            "peak_rss_bytes": peak_rss_bytes(),
            "duration_s": round(duration, 3),
            "gpu_hours": 0,
            "gpu_used": False,
            "cost_usd": 0,
        },
        "c06_handoff": _handoff(checkpoint, panel, w1_seen, w1_unseen),
        "next_step": (
            "C06 reads checkpoints/c05/w1_dev_whole_context.npz and builds the count "
            "decoder. Do not refit W1. Do not open sealed Jiang files. Do not replace "
            "the checkpoint with GWPS."
        ),
    }


def _handoff(
    checkpoint: dict[str, Any],
    panel: dict[str, Any],
    seen: dict[str, Any],
    unseen: dict[str, Any],
) -> dict[str, Any]:
    overlap = panel.get("n_overlap")
    return {
        "checkpoint": "checkpoints/c05/w1_dev_whole_context.npz",
        "weights_sha256": checkpoint["weights_sha256"],
        "format": checkpoint["format"],
        "seed": SEED,
        "fold_id": "dev_whole_context",
        "stage_a_formula": (
            "For a training target, center + loadings @ ((1-lambda) * target_coefficient). "
            "For any other target, the training center. Context offset and interaction "
            "are zero outside K562 essential and RPE1 essential."
        ),
        "gene_axis": "intersection of the two essential screens, not the 18533 official genes",
        "genes_outside_axis": "missing, not zero",
        "inference_inputs": [
            "frozen_model_weights",
            "official_control_features",
            "phase_manifest",
            "target_gene",
        ],
        "inference_must_not_read": [
            "experimental response files",
            "GWPS",
            "sealed Jiang responses",
            "donor response memory",
        ],
        "official_panel_training_overlap": overlap,
        "official_panel_behavior": (
            "Targets absent from the essential training set use the unseen fallback. "
            "The fallback is the learned training-center prior, applied by the same rule "
            "to every absent target. Shrinkage does not change that prediction."
        ),
        "decoder": "not fit in C05; C06 owns distribution-faithful count sampling",
        "proxy_residual_pearson_seen": seen["residual_pearson_mean"],
        "proxy_residual_pearson_unseen": unseen["residual_pearson_mean"],
        "proxy_is_not_official_score": True,
        "do_not_refit_on_validation_targets": True,
    }


def _write_tables(
    report_dir: Path,
    evaluation: dict[str, Any],
    fit: dict[str, Any],
    seen: list[str],
    unseen: list[str],
    family: dict[str, Any],
) -> None:
    experiment = report_dir / "experiments"
    experiment.mkdir(parents=True, exist_ok=True)
    summary_fields = [
        "model",
        "stratum",
        "n_targets",
        "n_scored_response_pearson",
        "response_pearson_mean",
        "n_scored_residual_pearson",
        "residual_pearson_mean",
        "sign_agreement_mean",
        "residual_cosine_mean",
        "magnitude_pearson",
        "mean_inverse_rank",
        "mean_abs_amplitude_gap",
        "official_metric",
    ]
    with (experiment / "W0_baselines.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields, extrasaction="ignore")
        writer.writeheader()
        for row in evaluation["summaries"]:
            if row["stratum"] in {"all", "seen", "unseen"}:
                writer.writerow(row)
    target_fields = [
        "model",
        "target",
        "stratum",
        "n_genes",
        "response_pearson",
        "residual_pearson",
        "sign_agreement",
        "residual_cosine",
        "mean_abs_prediction",
        "mean_abs_truth",
        "amplitude_gap",
        "inverse_rank",
        "retrieval_rank",
        "official_metric",
        "n_targets_in_fold",
    ]
    with (experiment / "signal_diagnostics.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=target_fields, extrasaction="ignore")
        writer.writeheader()
        for row in evaluation["per_target"]:
            public = {key: value for key, value in row.items() if key not in _PRIVATE_ROW_KEYS}
            public["n_targets_in_fold"] = 218
            public["official_metric"] = False
            writer.writerow(public)
    folds = {
        "primary_fold": "dev_whole_context",
        "seed": SEED,
        "n_components": N_COMPONENTS,
        "lambda_b2": fit["gene_lambda"]["lambda"],
        "lambda_w1": fit["program_lambda"]["lambda"],
        "selection_objective": "leave_one_training_context_out_mse",
        "selection_contexts": ["replogle_k562_essential", "replogle_rpe1_essential"],
        "development_context": "jiang_a549",
        "development_labels_used_in_fit": False,
        "gwps_in_baseline_fit": False,
        "sealed_opened_for_selection": False,
        "sealed_manifest_sha256": SEALED_MANIFEST_SHA256,
        "sealed_content_sha256": SEALED_CONTENT_SHA256,
        "n_seen": len(seen),
        "n_unseen": len(unseen),
        "family_targets": list(FAMILY_TARGETS),
        "family_underpowered": True,
        "family_lambda_w1": family["program_lambda"],
        "official_metric": False,
        "lambda_grid_b2": fit["gene_lambda"]["grid"],
        "lambda_grid_w1": fit["program_lambda"]["grid"],
    }
    write_public_json(experiment / "W0_folds.json", folds)


def _examples(evaluation: dict[str, Any]) -> dict[str, list[dict[str, Any]]]:
    return {
        "checkpoint_w1_seen_response_pearson": _extremes(
            evaluation, "W1", "seen", "response_pearson"
        ),
        "checkpoint_w1_unseen_response_pearson": _extremes(
            evaluation, "W1", "unseen", "response_pearson"
        ),
        "lambda0_w1_seen_residual_pearson": _extremes(
            evaluation, "W1_lambda0", "seen", "residual_pearson"
        ),
        "lambda0_w1_unseen_residual_pearson": _extremes(
            evaluation, "W1_lambda0", "unseen", "residual_pearson"
        ),
    }


def _extremes(
    evaluation: dict[str, Any],
    model: str,
    stratum: str,
    metric: str,
) -> dict[str, list[dict[str, Any]]]:
    rows = []
    for row in evaluation["per_target"]:
        if row["model"] == model and row["stratum"] == stratum and row[metric] is not None:
            public = {key: value for key, value in row.items() if key not in _PRIVATE_ROW_KEYS}
            rows.append(public)
    ordered = sorted(rows, key=lambda row: float(row[metric]))
    return {"lowest": ordered[:5], "highest": ordered[-5:]}


def _reading(fit: dict[str, Any], evaluation: dict[str, Any]) -> dict[str, Any]:
    """State what the numbers can and cannot be used for. This does not change the checkpoint."""

    lam = float(fit["program_lambda"]["lambda"])
    b0 = _summary(evaluation, "B0", "all")
    return {
        "selected_program_lambda": lam,
        "checkpoint_is_training_center": lam == 1.0,
        "checkpoint_target_specific_residual_defined": lam < 1.0,
        "lambda0_is_checkpoint": False,
        "lambda0_role": "sensitivity_not_selected_on_jiang",
        "b0_mean_inverse_rank": b0["mean_inverse_rank"],
        "b0_residual_pearson_mean": b0["residual_pearson_mean"],
        "b0_note": (
            "B0 predicts zero. After subtracting the Replogle training mean, a near-zero "
            "Mixscale profile correlates with the negative of that mean. The inverse rank "
            "stays at the tie value, so this residual correlation is not target identity."
        ),
        "cross_assay_note": (
            "Training values are CPM log2 fold changes. Jiang values are Mixscale log2 fold "
            "changes. Mean squared error and magnitude are not on one scale. Response Pearson "
            "and template-removed Pearson are shape diagnostics, not official Flex scores."
        ),
    }


def _summary(evaluation: dict[str, Any], model: str, stratum: str) -> dict[str, Any]:
    for row in evaluation["summaries"]:
        if row["model"] == model and row["stratum"] == stratum:
            return row
    raise DataError(f"missing summary for {model} {stratum}")


def _public_lambda(selected: dict[str, Any]) -> dict[str, Any]:
    return {
        "lambda": selected["lambda"],
        "objective": selected["objective"],
        "development_labels_used": False,
        "grid": selected["grid"],
    }


def _panel_overlap(path: Path | None, train_targets: set[str]) -> dict[str, Any]:
    if path is None or not path.is_file():
        return {"status": "absent", "n_overlap": None, "official_metric": False}
    digest = file_hash(path)
    if digest != PANEL_SHA256:
        return {
            "status": "hash_mismatch",
            "n_overlap": None,
            "sha256": digest,
            "official_metric": False,
        }
    panel = set(read_official_symbols(path))
    overlap = sorted(train_targets & panel)
    return {
        "status": "measured",
        "sha256": digest,
        "n_panel": len(panel),
        "n_overlap": len(overlap),
        "overlap_targets": overlap,
        "used_for_model_selection": False,
        "official_metric": False,
    }


def _artifact_manifest(repo: Path, checkpoint: dict[str, Any]) -> TrainingArtifactManifest:
    permissions = load_permissions(repo / "configs/compliance/permissions.yaml")
    return TrainingArtifactManifest(
        artifact_id="c05-w1-dev-whole-context",
        seed=SEED,
        input_data_origin="replogle2022-essential-k562-rpe1",
        fold_ids=("dev_whole_context",),
        training_inputs=("experimental_perturbation_response",),
        inference_inputs=("frozen_model_weights", "official_control_features", "phase_manifest"),
        weights_sha256=checkpoint["weights_sha256"],
        permissions=permissions,
    )


def _load_open_context(processed_dir: Path, context_id: str) -> ContextMatrix:
    name = _OPEN_NPZ[context_id]
    path = processed_dir / name
    assert_not_sealed(path)
    profile = profile_set_from_npz(path, context_id)
    return ContextMatrix(profile.context_id, profile.genes, profile.targets, profile.matrix)


def _load_projection(path: Path) -> dict[str, Any]:
    payload = np.load(path, allow_pickle=False)
    genes = tuple(str(gene) for gene in payload["genes"].tolist())
    contexts = [str(item) for item in payload["row_contexts"].tolist()]
    targets = [str(item) for item in payload["row_targets"].tolist()]
    return {
        "genes": genes,
        "center": np.asarray(payload["center"], dtype=np.float64),
        "loadings": np.asarray(payload["loadings"], dtype=np.float64),
        "row_contexts": contexts,
        "row_targets": targets,
    }


def _assert_projection_contexts(contexts: list[str]) -> None:
    if any(context.startswith("jiang_") or "gwps" in context for context in contexts):
        raise DataError("frozen projection includes Jiang or GWPS rows")
    if set(contexts) != {"replogle_k562_essential", "replogle_rpe1_essential"}:
        raise DataError("frozen projection is not the two essential screens")


def _without_targets(profile: ContextMatrix, excluded: frozenset[str]) -> ContextMatrix:
    keep = [index for index, target in enumerate(profile.targets) if target not in excluded]
    if not keep:
        raise DataError(f"{profile.context_id} has no targets after the family exclusion")
    targets = tuple(profile.targets[index] for index in keep)
    return ContextMatrix(profile.context_id, profile.genes, targets, profile.matrix[keep])


def _only_targets(profile: ContextMatrix, included: frozenset[str]) -> ContextMatrix:
    keep = [index for index, target in enumerate(profile.targets) if target in included]
    if not keep:
        raise DataError(f"{profile.context_id} has none of the family-blocked targets")
    targets = tuple(profile.targets[index] for index in keep)
    return ContextMatrix(profile.context_id, profile.genes, targets, profile.matrix[keep])


def _verify_frozen(processed_dir: Path) -> dict[str, str]:
    found = {}
    for name, expected in _FROZEN_HASHES.items():
        path = processed_dir / name
        if not path.is_file():
            raise DataError(f"frozen C04 file is missing: {name}")
        digest = frozen_byte_hash(path)
        if digest != expected:
            raise DataError(f"{name} hash does not match the C04 baseline")
        found[name] = digest
    return found


def _assert_checkpoint_dir(path: Path) -> None:
    resolved = path.resolve()
    text = resolved.as_posix()
    if not text.startswith("/workspace/"):
        raise DataError("C05 checkpoints must stay on /workspace")
    if "/data/processed/" in f"{text}/":
        raise DataError("checkpoints do not belong in the processed tables")


def _git_ignored(repo: Path, path: Path) -> bool:
    proc = subprocess.run(
        ["git", "check-ignore", "-q", "--", path.as_posix()],
        cwd=repo,
        check=False,
    )
    return proc.returncode == 0


def _blockers(audit: dict[str, Any]) -> list[str]:
    if audit.get("status") == "measured":
        return []
    return [str(audit.get("reason") or "GWPS grouping audit was not measured")]


def _write_checkpoint_sidecar(path: Path, document: dict[str, Any]) -> None:
    sidecar = {
        "checkpoint": document["checkpoint"]["path"],
        "weights_sha256": document["checkpoint"]["weights_sha256"],
        "c06_handoff": document["c06_handoff"],
        "gwps_in_baseline_fit": False,
        "promoted_gwps": False,
    }
    write_public_json(path, sidecar)


def _profile_from_matrix(profile: ContextMatrix) -> ProfileSet:
    return ProfileSet(profile.context_id, profile.genes, profile.targets, profile.matrix)
