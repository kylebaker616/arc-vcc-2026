"""C04B handoff: GWPS checksum, coverage QC, and an optional retrieval comparison."""

from __future__ import annotations

import json
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from vcc26.data.gwps import (
    assert_not_sealed,
    classify_perturbations,
    collection_days_from_description,
    decide_c04b,
    expression_supervision,
    expression_symbols,
    read_official_symbols,
    seen_unseen,
    symbol_from_label,
)
from vcc26.data.gwps_profiles import gwps_profiles_for_targets, profile_set_from_npz
from vcc26.data.hashing import file_hash
from vcc26.data.retrieval_compare import (
    fit_shrinkage,
    mean_template,
    paired_residual_delta,
    predict_context,
    shared_pair_rows,
)
from vcc26.environment import fingerprint
from vcc26.inference.memory import peak_rss_bytes
from vcc26.io.controls import write_public_json
from vcc26.io.step_c01 import capture_git

ARTICLE_ID = 20029387
FILE_ID = 35774443
PANEL_SHA256 = "f57edd7b912ebd718efc7ee9d0f334772513e7cc418d133ce525470e373b3276"
PANEL_BYTES = 1906
GENE_SHA256 = "25bfa66715e186bebabce7ac788bbcea47e2bf59ca70be1f8f3a06f2f0e47201"
GENE_BYTES = 119295
_ESSENTIAL_CONTEXTS = (
    ("replogle_k562_essential", "replogle_k562_essential.logfc.npz"),
    ("replogle_rpe1_essential", "replogle_rpe1_essential.logfc.npz"),
)


def run_c04b(
    *,
    repo: Path,
    h5ad: Path,
    panel_path: Path,
    gene_axis_path: Path,
    processed_dir: Path,
    assay_summary: Path,
    audit_output: Path,
    qc_output: Path,
    pairs_output: Path,
    step_output: Path,
) -> dict[str, Any]:
    started = time.perf_counter()
    sealed = processed_dir / "sealed_fold.json"
    sealed_mtime = sealed.stat().st_mtime_ns
    decoder = repo / "src/vcc26/inference/decode.py"
    permissions = repo / "configs/compliance/permissions.yaml"
    decoder_sha = file_hash(decoder)
    permissions_sha = file_hash(permissions)
    article = _fetch_article(ARTICLE_ID)
    remote = _remote_file(article, FILE_ID)
    local_md5 = file_hash(h5ad, "md5")
    local_sha = file_hash(h5ad)
    local_bytes = h5ad.stat().st_size
    checksum_ok = (
        local_bytes == int(remote["size"])
        and local_md5 == remote["computed_md5"]
        and local_md5 == remote["supplied_md5"]
    )
    panel_status = _restore_official_csv(
        assay_summary,
        ("independently_measured", "target_panel", "exact_order"),
        "target_gene",
        panel_path,
        PANEL_SHA256,
        PANEL_BYTES,
    )
    gene_status = _restore_official_csv(
        assay_summary,
        ("independently_measured", "official_gene_order", "exact_order"),
        "gene_name",
        gene_axis_path,
        GENE_SHA256,
        GENE_BYTES,
    )
    audit_command = [
        sys.executable,
        str(repo / "scripts/c04b_gwps_audit.py"),
        "--h5ad",
        str(h5ad),
        "--panel",
        str(panel_path),
        "--gene-axis",
        str(gene_axis_path),
        "--obs-target-col",
        "gene_transcript",
        "--output",
        str(audit_output),
    ]
    audit_run = subprocess.run(audit_command, cwd=repo, capture_output=True, text=True, check=False)
    audit = json.loads(audit_output.read_text(encoding="utf-8")) if audit_output.is_file() else {}
    panel = read_official_symbols(panel_path)
    official_genes = set(read_official_symbols(gene_axis_path))
    gwps_obs = _read_obs(h5ad)
    essential_obs = _read_obs(repo / "data/raw/replogle/K562_essential_raw_bulk_01.h5ad")
    rpe_path = repo / "data/raw/replogle/rpe1_raw_bulk_01.h5ad"
    rpe_genes = set(expression_symbols(_backed_var(rpe_path)))
    gwps_qc = classify_perturbations(
        gwps_obs["symbols"],
        num_cells=gwps_obs["num_cells"],
        pct_expr=gwps_obs["pct_expr"],
        energy_p=gwps_obs["energy_p"],
        is_control=gwps_obs["is_control"],
        panel=panel,
        expression_axis=gwps_obs["expression"],
    )
    essential_qc = classify_perturbations(
        essential_obs["symbols"],
        num_cells=essential_obs["num_cells"],
        pct_expr=essential_obs["pct_expr"],
        energy_p=essential_obs["energy_p"],
        is_control=essential_obs["is_control"],
        panel=panel,
        expression_axis=essential_obs["expression"],
    )
    essential_targets = _targets_from_parquet(
        processed_dir / "replogle_k562_essential.obs.parquet"
    ) | _targets_from_parquet(processed_dir / "replogle_rpe1_essential.obs.parquet")
    development_targets = _targets_from_parquet(processed_dir / "jiang_a549.obs.parquet")
    gwps_targets = _all_targets(gwps_obs)
    assignment = seen_unseen(essential_targets, gwps_targets, development_targets)
    supervision = expression_supervision(
        official_genes,
        set(essential_obs["expression"]) | rpe_genes,
        set(gwps_obs["expression"]),
    )
    days = collection_days_from_description(str(article.get("description") or ""))
    days["h5ad_uns_keys"] = gwps_obs["uns_keys"]
    days["collection_day_column_in_obs"] = False
    comparison: dict[str, Any]
    try:
        comparison = _compare(
            processed_dir=processed_dir,
            h5ad=h5ad,
            essential_targets=essential_targets,
            development_targets=development_targets,
            pairs_output=pairs_output,
        )
    except Exception as exc:
        comparison = {
            "status": "DEFER",
            "error": f"{type(exc).__name__}: {exc}",
            "decoder_invoked": False,
            "official_metric": False,
        }
    labels_ok = (
        audit_run.returncode == 0
        and audit.get("target_label_column") == "gene_transcript"
        and audit.get("panel_var_names_overlap_count") == 0
        and gwps_qc["n_raw_targets"] > 0
    )
    paired = comparison.get("paired") or {}
    decision = decide_c04b(
        checksum_ok=checksum_ok,
        labels_ok=labels_ok,
        raw_panel_overlap=int(gwps_qc["panel_raw_targeted_count"]),
        essential_targeted_overlap=int(essential_qc["panel_raw_targeted_count"]),
        paired_targets=paired.get("n_paired_targets"),
        mean_paired_delta=paired.get("mean_paired_delta"),
        fraction_targets_improved=paired.get("fraction_targets_improved"),
    )
    if sealed.stat().st_mtime_ns != sealed_mtime:
        raise RuntimeError("sealed fold mtime changed during C04B")
    if file_hash(decoder) != decoder_sha or file_hash(permissions) != permissions_sha:
        raise RuntimeError("decoder or permissions changed during C04B")
    qc_document = {
        "assumed_k562_expressed_panel_genes": 241,
        "k562_essential_day": days["k562_essential_day"],
        "k562_gwps_day": days["k562_gwps_day"],
        "rpe1_essential_day": days["rpe1_essential_day"],
        "collection_day_source": days["source"],
        "collection_day_in_h5ad": False,
        "k562_essential": _qc_public(essential_qc),
        "k562_gwps": _qc_public(gwps_qc),
        "assumption_check": {
            "essential_expression_axis_matches_241": (
                essential_qc["panel_expression_axis_count"] == 241
            ),
            "essential_targeted_panel_genes": essential_qc["panel_raw_targeted_count"],
            "gwps_expression_axis_panel_genes": gwps_qc["panel_expression_axis_count"],
            "gwps_raw_targeted_panel_genes": gwps_qc["panel_raw_targeted_count"],
            "expressed_is_not_targeted": essential_qc["panel_raw_targeted_count"] == 0,
        },
        "mann_whitney_counts_quantiles_gwps_perturbations": _quantiles(gwps_obs["mann_whitney"]),
        "training_union": assignment,
        "expression_supervision": supervision,
        "sealed_contexts_opened": False,
    }
    write_public_json(qc_output, _jsonable(qc_document))
    duration = time.perf_counter() - started
    document = {
        "step": "C04B",
        "status": "pass" if checksum_ok and labels_ok else "blocked",
        "decision": decision["decision"],
        "challenger": decision["challenger"],
        "reason": decision["reason"],
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git": capture_git(repo),
        "environment": fingerprint(),
        "figshare": {
            "article_id": ARTICLE_ID,
            "doi": article.get("doi"),
            "license": (article.get("license") or {}).get("name"),
            "article_bytes": article.get("size"),
            "file_id": FILE_ID,
            "file_name": remote["name"],
            "remote_bytes": remote["size"],
            "remote_computed_md5": remote["computed_md5"],
            "remote_supplied_md5": remote["supplied_md5"],
            "download_url": remote["download_url"],
        },
        "local_file": {
            "path": "data/raw/replogle/K562_gwps_raw_bulk_01.h5ad",
            "bytes": local_bytes,
            "md5": local_md5,
            "sha256": local_sha,
            "md5_matches_figshare_computed": local_md5 == remote["computed_md5"],
            "md5_matches_figshare_supplied": local_md5 == remote["supplied_md5"],
            "bytes_match_figshare": local_bytes == int(remote["size"]),
        },
        "official_tables": {
            "panel_path": "alias://VCC_DATA_ROOT/pert_counts.csv",
            "panel_status": panel_status,
            "panel_sha256": file_hash(panel_path),
            "panel_bytes": panel_path.stat().st_size,
            "gene_axis_status": gene_status,
            "gene_axis_sha256": file_hash(gene_axis_path),
            "gene_axis_bytes": gene_axis_path.stat().st_size,
        },
        "collection_days": days,
        "audit": {
            "returncode": audit_run.returncode,
            "stdout": audit_run.stdout.strip(),
            "stderr": audit_run.stderr.strip(),
            "output": "reports/c04b_gwps_coverage.json",
            "panel_targeted_overlap_count": audit.get("panel_targeted_overlap_count"),
            "panel_measured_expression_axis_count": audit.get(
                "panel_measured_expression_axis_count"
            ),
            "panel_unparsed_index_overlap_count": audit.get("panel_unparsed_index_overlap_count"),
            "panel_var_names_overlap_count": audit.get("panel_var_names_overlap_count"),
            "targeted_distinct_raw": audit.get("targeted_distinct_raw"),
            "official_gene_axis_count": audit.get("official_gene_axis_count"),
            "source_expression_axis_in_official_count": audit.get(
                "source_expression_axis_in_official_count"
            ),
            "qc_status": audit.get("qc_status"),
            "sha256": audit.get("sha256"),
        },
        "qc": {
            "output": "reports/c04b_gwps_qc.json",
            "essential_targeted_panel": essential_qc["panel_raw_targeted_count"],
            "essential_expression_panel": essential_qc["panel_expression_axis_count"],
            "gwps_raw_targeted_panel": gwps_qc["panel_raw_targeted_count"],
            "gwps_expression_panel": gwps_qc["panel_expression_axis_count"],
            "gwps_qc_valid_panel": gwps_qc["panel_qc_valid_count"],
            "gwps_strong_response_panel": gwps_qc["panel_strong_response_count"],
            "gwps_weak_panel": gwps_qc["panel_weak_count"],
            "gwps_raw_targets": gwps_qc["n_raw_targets"],
            "gwps_qc_valid_targets": gwps_qc["n_qc_valid_targets"],
            "gwps_strong_response_targets": gwps_qc["n_strong_response_targets"],
        },
        "development_reassignment": {
            "context": "jiang_a549",
            "original_seen": assignment["original_seen"],
            "original_unseen": assignment["original_unseen"],
            "augmented_seen": assignment["augmented_seen"],
            "augmented_unseen": assignment["augmented_unseen"],
            "n_essential_train_targets": assignment["n_essential_train_targets"],
            "n_gwps_targets": assignment["n_gwps_targets"],
            "n_augmented_train_targets": assignment["n_augmented_train_targets"],
            "n_gained_seen": len(assignment["gained_seen_targets"]),
            "sealed_contexts_opened": False,
        },
        "expression_supervision": supervision,
        "comparison": comparison,
        "baseline_protection": {
            "c04_processed_tables_rewritten": False,
            "sealed_fold_opened": False,
            "sealed_mtime_unchanged": True,
            "decoder_sha256": decoder_sha,
            "decoder_invoked": False,
            "permissions_sha256": permissions_sha,
            "permissions_unchanged": True,
            "c05_checkpoint_present": _checkpoint_present(repo / "checkpoints"),
        },
        "commands": [
            {
                "command": "GET https://api.figshare.com/v2/articles/20029387",
                "exit_code": 0,
            },
            {
                "command": " ".join(audit_command),
                "exit_code": audit_run.returncode,
            },
        ],
        "duration_s": round(duration, 3),
        "resources": {
            "peak_rss_bytes": peak_rss_bytes(),
            "duration_s": round(duration, 3),
            "gpu_hours": 0,
            "cost_usd": 0,
            "billing_note": (
                "No new pod was created and the GPU was not used. Incremental "
                "GPU-hours are 0. A live RunPod price was not read. The published "
                "card is not a quote for this already provisioned pod."
            ),
        },
    }
    write_public_json(step_output, _jsonable(document))
    return document


def _compare(
    *,
    processed_dir: Path,
    h5ad: Path,
    essential_targets: set[str],
    development_targets: set[str],
    pairs_output: Path,
) -> dict[str, Any]:
    donors = [
        profile_set_from_npz(processed_dir / filename, context_id)
        for context_id, filename in _ESSENTIAL_CONTEXTS
    ]
    truth = profile_set_from_npz(processed_dir / "jiang_a549.logfc.npz", "jiang_a549")
    needed = essential_targets | development_targets
    gwps, load_meta = gwps_profiles_for_targets(h5ad, needed)
    holdouts = tuple(profile.context_id for profile in donors)
    essential_params = fit_shrinkage(donors, gwps=None, holdout_context_ids=holdouts)
    gwps_params = fit_shrinkage(donors, gwps=gwps, holdout_context_ids=holdouts)
    template = mean_template(donors, truth.genes)
    essential_pred = predict_context(
        truth,
        donors,
        gwps=None,
        template_profiles=donors,
        alpha=essential_params["alpha"],
        lam=essential_params["lambda"],
    )
    gwps_pred = predict_context(
        truth,
        donors,
        gwps=gwps,
        template_profiles=donors,
        alpha=gwps_params["alpha"],
        lam=gwps_params["lambda"],
    )
    untrained_pred = predict_context(
        truth,
        donors,
        gwps=gwps,
        template_profiles=donors,
        alpha=0.5,
        lam=0.0,
    )
    shared = shared_pair_rows(truth, essential_pred, gwps_pred, template)
    untrained_rows = shared_pair_rows(truth, essential_pred, untrained_pred, template)
    essential_target_set = set()
    for donor in donors:
        essential_target_set.update(donor.targets)
    strata = _donor_strata(shared, essential_target_set, set(gwps.targets))
    paired = _delta_from_shared(shared, "residual_pearson_left", "residual_pearson_right")
    untrained_paired = _delta_from_shared(
        untrained_rows,
        "residual_pearson_left",
        "residual_pearson_right",
    )
    _write_pairs(pairs_output, shared, donors, gwps)
    return {
        "status": "measured",
        "official_metric": False,
        "proxy": "jiang_a549_mixscale_log2fc_template_removed_pearson",
        "decoder_invoked": False,
        "decoder_reason": (
            "The unchanged count decoder caps chunks at 256 genes and the official "
            "control count matrices are not mounted. Neither arm called it."
        ),
        "template": "mean of frozen essential K562 and RPE1 profiles; GWPS not in the template",
        "hyperparameters_fit_on": list(holdouts),
        "development_labels_used_in_fit": False,
        "essential_retrieval": essential_params,
        "gwps_retrieval": gwps_params,
        "untrained_equal_donor": {
            "alpha": 0.5,
            "lambda": 0.0,
            "paired_against_essential": untrained_paired,
        },
        "paired": paired,
        "paired_scope": (
            "Targets where both arms have a finite template-removed Pearson. "
            "GWPS-only targets are reported in donor_strata and are not in this delta."
        ),
        "donor_strata": strata,
        "residual_pearson_essential": _mean_key(shared, "residual_pearson_left"),
        "residual_pearson_gwps": _mean_key(shared, "residual_pearson_right"),
        "sign_agreement_essential": _mean_key(shared, "sign_agreement_left"),
        "sign_agreement_gwps": _mean_key(shared, "sign_agreement_right"),
        "magnitude_pearson_essential": _column_pearson(shared, "mean_abs_left", "mean_abs_truth"),
        "magnitude_pearson_gwps": _column_pearson(shared, "mean_abs_right", "mean_abs_truth"),
        "gwps_load": load_meta,
        "pairs_csv": "reports/experiments/c04b_retrieval_pairs.csv",
    }


def _donor_strata(
    rows: list[dict[str, Any]],
    essential_targets: set[str],
    gwps_targets: set[str],
) -> dict[str, Any]:
    buckets: dict[str, list[dict[str, Any]]] = {
        "both_donors": [],
        "gwps_only": [],
        "essential_only": [],
        "neither": [],
    }
    for row in rows:
        target = str(row["target"])
        essential = target in essential_targets
        gwps_present = target in gwps_targets
        if essential and gwps_present:
            buckets["both_donors"].append(row)
        elif gwps_present:
            buckets["gwps_only"].append(row)
        elif essential:
            buckets["essential_only"].append(row)
        else:
            buckets["neither"].append(row)
    summary = {}
    for name, group in buckets.items():
        summary[name] = {
            "n_targets": len(group),
            "residual_pearson_essential": _mean_key(group, "residual_pearson_left"),
            "residual_pearson_gwps": _mean_key(group, "residual_pearson_right"),
            "sign_agreement_essential": _mean_key(group, "sign_agreement_left"),
            "sign_agreement_gwps": _mean_key(group, "sign_agreement_right"),
        }
    return summary


def _delta_from_shared(
    rows: list[dict[str, Any]],
    left_key: str,
    right_key: str,
) -> dict[str, float | int | None]:
    converted = [
        {"target": row["target"], "residual_pearson": row[left_key]}
        for row in rows
    ]
    other = [
        {"target": row["target"], "residual_pearson": row[right_key]}
        for row in rows
    ]
    return paired_residual_delta(converted, other)


def _write_pairs(
    path: Path,
    rows: list[dict[str, Any]],
    donors: list[Any],
    gwps: Any,
) -> None:
    essential = set()
    for donor in donors:
        essential.update(donor.targets)
    gwps_targets = set(gwps.targets)
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "target",
        "n_genes",
        "essential_donor",
        "gwps_donor",
        "residual_pearson_essential",
        "residual_pearson_gwps",
        "sign_agreement_essential",
        "sign_agreement_gwps",
        "mean_abs_essential",
        "mean_abs_gwps",
        "mean_abs_truth",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = __import__("csv").DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            target = str(row["target"])
            writer.writerow(
                {
                    "target": target,
                    "n_genes": row["n_genes"],
                    "essential_donor": target in essential,
                    "gwps_donor": target in gwps_targets,
                    "residual_pearson_essential": row["residual_pearson_left"],
                    "residual_pearson_gwps": row["residual_pearson_right"],
                    "sign_agreement_essential": row["sign_agreement_left"],
                    "sign_agreement_gwps": row["sign_agreement_right"],
                    "mean_abs_essential": row["mean_abs_left"],
                    "mean_abs_gwps": row["mean_abs_right"],
                    "mean_abs_truth": row["mean_abs_truth"],
                }
            )


def _read_obs(path: Path) -> dict[str, Any]:
    import anndata as ad

    frame = ad.read_h5ad(path, backed="r")
    try:
        symbols = [symbol_from_label(str(name)) for name in frame.obs.index]
        return {
            "symbols": symbols,
            "num_cells": frame.obs["num_cells_filtered"].to_numpy(dtype=np.float64),
            "pct_expr": frame.obs["pct_expr"].to_numpy(dtype=np.float64),
            "energy_p": frame.obs["energy_test_p_value"].to_numpy(dtype=np.float64),
            "is_control": frame.obs["core_control"].astype(bool).to_numpy(),
            "mann_whitney": frame.obs["mann_whitney_counts"].to_numpy(dtype=np.float64),
            "expression": expression_symbols(frame.var),
            "uns_keys": [str(key) for key in frame.uns.keys()],
        }
    finally:
        frame.file.close()


def _backed_var(path: Path) -> pd.DataFrame:
    import anndata as ad

    frame = ad.read_h5ad(path, backed="r")
    try:
        return frame.var.copy()
    finally:
        frame.file.close()


def _targets_from_parquet(path: Path) -> set[str]:
    assert_not_sealed(path)
    frame = pd.read_parquet(path, columns=["target_gene"])
    return {str(item) for item in frame["target_gene"].tolist()}


def _all_targets(obs: dict[str, Any]) -> set[str]:
    control = obs["is_control"]
    return {
        symbol
        for symbol, is_control in zip(obs["symbols"], control, strict=True)
        if not is_control and symbol.casefold() != "non-targeting"
    }


def _qc_public(result: dict[str, Any]) -> dict[str, Any]:
    keep = {
        "n_observations",
        "n_control_rows",
        "n_raw_targets",
        "n_qc_valid_targets",
        "n_strong_response_targets",
        "panel_count",
        "panel_expression_axis_count",
        "panel_expression_axis_overlap",
        "panel_raw_targeted_count",
        "panel_raw_targeted",
        "panel_absent",
        "panel_qc_valid_count",
        "panel_qc_valid",
        "panel_weak_count",
        "panel_weak",
        "panel_strong_response_count",
        "panel_strong_response",
        "panel_expressed_not_targeted",
        "panel_targeted_not_on_expression_axis",
        "qc_rule",
    }
    return {key: result[key] for key in keep}


def _quantiles(values: np.ndarray) -> dict[str, float]:
    finite = np.asarray(values, dtype=np.float64)
    finite = finite[np.isfinite(finite)]
    return {
        "min": float(np.min(finite)),
        "p50": float(np.median(finite)),
        "p90": float(np.percentile(finite, 90)),
        "max": float(np.max(finite)),
    }


def _mean_key(rows: list[dict[str, Any]], key: str) -> float | None:
    values = [float(row[key]) for row in rows if row[key] is not None]
    if not values:
        return None
    return float(np.mean(values))


def _column_pearson(rows: list[dict[str, Any]], left: str, right: str) -> float | None:
    pairs = [
        (float(row[left]), float(row[right]))
        for row in rows
        if row[left] is not None and row[right] is not None
    ]
    if len(pairs) < 3:
        return None
    x = np.asarray([item[0] for item in pairs])
    y = np.asarray([item[1] for item in pairs])
    if float(np.std(x)) == 0.0 or float(np.std(y)) == 0.0:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def _checkpoint_present(path: Path) -> bool:
    if not path.is_dir():
        return False
    return any(item.is_file() for item in path.iterdir())


def _fetch_article(article_id: int) -> dict[str, Any]:
    request = urllib.request.Request(
        f"https://api.figshare.com/v2/articles/{article_id}",
        headers={"User-Agent": "vcc26-c04b"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        payload = json.load(response)
    if not isinstance(payload, dict):
        raise RuntimeError("Figshare article payload was not an object")
    return payload


def _remote_file(article: dict[str, Any], file_id: int) -> dict[str, Any]:
    for item in article.get("files") or []:
        if int(item.get("id", -1)) == file_id:
            return item
    raise RuntimeError(f"Figshare article is missing file {file_id}")


def _restore_official_csv(
    summary_path: Path,
    keys: tuple[str, ...],
    header: str,
    dest: Path,
    expected_sha: str,
    expected_bytes: int,
) -> str:
    if dest.is_file() and file_hash(dest) == expected_sha and dest.stat().st_size == expected_bytes:
        return "present_hash_matches_c01"
    document = json.loads(summary_path.read_text(encoding="utf-8"))
    node: Any = document
    for key in keys:
        node = node[key]
    symbols = [str(item) for item in node]
    raw = (header + "\n" + "\n".join(symbols) + "\n").encode("utf-8")
    import hashlib

    digest = hashlib.sha256(raw).hexdigest()
    if digest != expected_sha or len(raw) != expected_bytes:
        raise RuntimeError(f"{dest.name} restored bytes do not match the C01 hash")
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and file_hash(dest) != expected_sha:
        raise RuntimeError(f"refusing to overwrite {dest.name}; its hash is not the C01 hash")
    dest.write_bytes(raw)
    return "restored_from_c01a_exact_order"


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.floating):
        number = float(value)
        return number if np.isfinite(number) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value
