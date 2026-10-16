"""C04 handoff: licensed public CRISPRi tables and leakage-proof folds."""

from __future__ import annotations

import io
import json
import time
import zipfile
from pathlib import Path
from typing import Any

import numpy as np

from vcc26.data.assemble import build_tables, run_scientific_build
from vcc26.data.families import download_hgnc_groups
from vcc26.data.hashing import file_hash
from vcc26.data.limits import CONFIRM_ABOVE_BYTES
from vcc26.data.molz import audit_repository
from vcc26.environment import fingerprint
from vcc26.inference.memory import peak_rss_bytes
from vcc26.io.controls import write_public_json
from vcc26.io.step_c01 import capture_git

H1_COUNT_BYTES = 15_482_497_461
H1_COUNT_SHA256 = "a09977104fefb622368ca74b50c9d3c1e891733e6c83db07acfca49b0219c02b"
REPLOGLE_MD5 = {
    "K562_essential_raw_bulk_01.h5ad": "8321d5d3ffc99db2a5c71edca4189735",
    "rpe1_raw_bulk_01.h5ad": "74765fa87635467a869ea972356ae0e7",
}
JIANG_MD5 = "f077cba680a1affc599f5153d99b0e45"


def write_c04(
    step_out: Path,
    *,
    repo: Path,
    replogle_k562: Path,
    replogle_rpe1: Path,
    jiang_zip: Path,
    h1_zip: Path | None,
    processed_dir: Path,
    report_dir: Path,
    family_path: Path | None,
    acquire_families: bool,
) -> dict[str, Any]:
    started = time.perf_counter()
    commands: list[dict[str, Any]] = []
    blockers: list[str] = []
    molz = _molz(commands, blockers)
    if acquire_families and family_path is not None and not family_path.is_file():
        try:
            download_hgnc_groups(family_path)
            commands.append(
                {
                    "command": "download HGNC complete set",
                    "exit_code": 0,
                    "bytes": family_path.stat().st_size,
                }
            )
        except OSError as exc:
            blockers.append(f"HGNC download failed: {exc}")
    source_files = _source_files(replogle_k562, replogle_rpe1, jiang_zip)
    h1 = _h1_inventory(h1_zip)
    pie = _pie_readiness()
    scientific: dict[str, Any]
    if blockers and not _inputs_present(replogle_k562, replogle_rpe1, jiang_zip):
        scientific = {
            "status": "blocked",
            "scientific_gate": "BLOCKED",
            "reason": "required licensed files are missing",
            "limitations": blockers,
        }
    else:
        tables = build_tables(
            replogle_k562=replogle_k562,
            replogle_rpe1=replogle_rpe1,
            jiang_zip=jiang_zip,
        )
        scientific = run_scientific_build(
            tables,
            processed_dir=processed_dir,
            report_dir=report_dir,
            family_path=family_path if family_path is not None and family_path.is_file() else None,
            source_files=source_files,
        )
    write_public_json(report_dir / "mol_z_dataset_audit.json", molz)
    write_public_json(report_dir / "pie_readiness.json", pie)
    write_public_json(report_dir / "h1_benchmark_inventory.json", h1)
    write_public_json(
        report_dir / "dataset_manifest.json",
        {"files": source_files, "not_downloaded": _not_downloaded()},
    )
    duration = time.perf_counter() - started
    document = {
        "step": "C04",
        "status": scientific.get("status", "blocked"),
        "scientific_gate": scientific.get("scientific_gate", "BLOCKED"),
        "generated_at": _now(),
        "git": capture_git(repo),
        "environment": fingerprint(),
        "commands": commands,
        "mol_z_status": molz.get("status", "BLOCKED"),
        "mol_z_commit": molz.get("commit"),
        "c04r_executed": False,
        "pie_status": pie["status"],
        "w2r_status": "DEFER",
        "h1_in_training": False,
        "h1_primary_holdout": False,
        "downloads_above_10gb": False,
        "confirm_above_bytes": CONFIRM_ABOVE_BYTES,
        "holdout_labels_in_training": scientific.get("holdout_labels_in_training", False),
        "w1_reads_response_files": False,
        "n_training_contexts": scientific.get("n_training_contexts", 0),
        "n_development_holdout_contexts": scientific.get("n_development_holdout_contexts", 0),
        "n_sealed_contexts": scientific.get("n_sealed_contexts", 0),
        "usable_context_count": scientific.get("usable_context_count", 0),
        "sealed_independent_confirmation": scientific.get("sealed_independent_confirmation"),
        "limitations": scientific.get("limitations", []),
        "missing_gene_rates": scientific.get("missing_gene_rates", []),
        "source_files": source_files,
        "not_downloaded": _not_downloaded(),
        "table_artifacts": scientific.get("artifacts", {}),
        "duration_s": round(duration, 3),
        "resources": {
            "peak_rss_bytes": peak_rss_bytes(),
            "duration_s": round(duration, 3),
            "gpu_hours": 0,
            "cost_usd": 0,
        },
        "blockers": blockers,
        "next_step": (
            "C05 trains W1 on the dev_whole_context fold only. "
            "Do not open data/processed/c04/sealed_fold.json for model selection. "
            "Do not train on jiang_* or on the H1 reference."
        ),
    }
    write_public_json(step_out, document)
    return document


def _inputs_present(*paths: Path) -> bool:
    return all(path.is_file() for path in paths)


def _molz(commands: list[dict[str, Any]], blockers: list[str]) -> dict[str, Any]:
    try:
        molz = audit_repository()
        commands.append(
            {
                "command": "GET https://api.github.com/repos/xinyizhanglab/perturbation-decomposition",
                "exit_code": 0,
                "commit": molz.get("commit"),
                "license": molz.get("github_license_spdx"),
            }
        )
    except OSError as exc:
        molz = {
            "status": "BLOCKED",
            "reasons": [f"GitHub audit failed: {exc}"],
            "c04r_executed": False,
        }
        blockers.append(molz["reasons"][0])
        commands.append({"command": "GitHub perturbation-decomposition audit", "exit_code": 1})
    return molz


def _source_files(k562: Path, rpe1: Path, jiang: Path) -> list[dict[str, Any]]:
    rows = []
    for path, dataset_id, md5 in (
        (k562, "replogle2022-k562-essential-raw-bulk", REPLOGLE_MD5[k562.name]),
        (rpe1, "replogle2022-rpe1-essential-raw-bulk", REPLOGLE_MD5[rpe1.name]),
        (jiang, "jiang2024-de-results", JIANG_MD5),
    ):
        digest_md5 = file_hash(path, "md5")
        rows.append(
            {
                "dataset_id": dataset_id,
                "name": path.name,
                "bytes": path.stat().st_size,
                "sha256": file_hash(path),
                "md5": digest_md5,
                "expected_md5": md5,
                "md5_matches_upstream": digest_md5 == md5,
                "license": "CC-BY-4.0",
            }
        )
    return rows


def _h1_inventory(path: Path | None) -> dict[str, Any]:
    document: dict[str, Any] = {
        "label": "third_party_development_benchmark",
        "package": "forrestsheldon/vcc2026-h1-benchmark",
        "version": "v0.2.0",
        "code_license": "MIT",
        "derived_reference_relicensed": False,
        "official_2026_score": False,
        "in_training": False,
        "primary_holdout": False,
        "full_h1_h5ad_bytes": H1_COUNT_BYTES,
        "full_h1_h5ad_sha256": H1_COUNT_SHA256,
        "full_h1_downloaded": False,
        "reason_not_downloaded": (
            f"Arc adata_Training.h5ad is {H1_COUNT_BYTES} bytes, above {CONFIRM_ABOVE_BYTES}. "
            "Human confirmation was not given."
        ),
    }
    if path is None or not path.is_file():
        document["local_zip"] = None
        return document
    document["local_zip_bytes"] = path.stat().st_size
    document["local_zip_sha256"] = file_hash(path)
    with zipfile.ZipFile(path) as archive:
        manifest = json.loads(archive.read("benchmark_manifest.json"))
        raw = archive.read(
            "reference_cache/pseudobulk_moments_bulk_lognorm-1727b80e036f9c63.moments.npz"
        )
        moments = np.load(io.BytesIO(raw))
        document["moments_perts"] = int(moments["perts"].shape[0])
        document["moments_genes"] = int(moments["means"].shape[1])
    document["benchmark_name"] = manifest.get("benchmark")
    document["official_score_flag_in_manifest"] = manifest.get("official_score")
    document["reference_used_as_training_rows"] = 0
    return document


def _pie_readiness() -> dict[str, Any]:
    return {
        "status": "DEFER",
        "checkpoint": "arcinstitute/PIE_replogle_xdataset",
        "weights_file": "best_auprc.ckpt",
        "weights_downloaded": False,
        "weights_bytes_from_content_length": 966_412_013,
        "license_name": "Arc Research Institute PIE Model Non-Commercial License",
        "license_updated": "2026-10-02",
        "code_license": "CC-BY-NC-SA-4.0",
        "entrant_status": "unverified",
        "pie_enabled": False,
        "anonymous_context_inputs_verified": False,
        "reason": (
            "Weights were not downloaded. The noncommercial grant does not by itself "
            "establish this entry's entrant category, and prize use still needs that "
            "category recorded before a checkpoint is loaded."
        ),
    }


def _not_downloaded() -> list[dict[str, Any]]:
    return [
        {
            "dataset_id": "replogle2022-figshare-20029387-all",
            "bytes": 171_486_801_162,
            "license": "CC-BY-4.0",
            "reason": (
                "full article is above 10 GB; only the two essential raw-bulk files were taken"
            ),
        },
        {
            "dataset_id": "arc2025-h1-adata-training",
            "bytes": H1_COUNT_BYTES,
            "license": "public challenge object; third-party zip does not relicense it",
            "reason": "above 10 GB without human confirmation",
        },
        {
            "dataset_id": "nadig2024-hepg2-raw-singlecell",
            "bytes": None,
            "listed_size": "5.2G on the GEO FTP index",
            "license_status": "ambiguous",
            "reason": "GEO FTP listing does not state a copyright license",
        },
        {
            "dataset_id": "nadig2024-jurkat-raw-singlecell",
            "bytes": None,
            "listed_size": "8.7G on the GEO FTP index",
            "license_status": "ambiguous",
            "reason": "GEO FTP listing does not state a copyright license",
        },
        {
            "dataset_id": "jiang2024-seurat-rds",
            "license": "CC-BY-4.0",
            "reason": "individual RDS objects are 2.6-5.6 GB and this runtime does not parse RDS",
        },
        {
            "dataset_id": "tahoe-100m",
            "role": "optional_cell_state_pretraining_not_crispri_labels",
            "reason": "not required for the two-context minimum",
        },
        {
            "dataset_id": "scbasecount",
            "role": "optional_cell_state_pretraining_not_crispri_labels",
            "reason": "not required for the two-context minimum",
        },
    ]


def _now() -> str:
    from datetime import UTC, datetime

    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
