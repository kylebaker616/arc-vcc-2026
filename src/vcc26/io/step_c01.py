"""Machine-readable C01 handoff. Command text is captured, not invented."""

from __future__ import annotations

import re
import subprocess
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from vcc26.environment import fingerprint
from vcc26.io.controls import write_public_json

_HOME_PATH = re.compile(r"(?:/Users|/home)/[^\s\"']+")
_VCC_COMMANDS = (
    ["vcc", "--version"],
    ["vcc", "datasets", "list"],
    ["vcc", "prep", "--help"],
)


def redact_local_paths(text: str) -> str:
    return _HOME_PATH.sub("${HOME}/…", text)


def capture_commands(argv_groups: tuple[list[str], ...] = _VCC_COMMANDS) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for argv in argv_groups:
        command = " ".join(argv)
        try:
            proc = subprocess.run(
                argv,
                capture_output=True,
                text=True,
                timeout=60,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            rows.append(
                {
                    "command": command,
                    "exit_code": None,
                    "output": redact_local_paths(str(exc)),
                }
            )
            continue
        rows.append(
            {
                "command": command,
                "exit_code": proc.returncode,
                "output": redact_local_paths(proc.stdout + proc.stderr),
            }
        )
    return rows


def capture_git(repo: Path) -> dict[str, Any]:
    def run(*args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            ["git", *args],
            cwd=repo,
            capture_output=True,
            text=True,
            check=False,
        )

    sha_proc = run("rev-parse", "HEAD")
    status_proc = run("status", "--short")
    diff_proc = run("diff", "--stat")
    sha = sha_proc.stdout.strip() if sha_proc.returncode == 0 and sha_proc.stdout.strip() else None
    status = redact_local_paths(status_proc.stdout.strip())
    diff_stat = redact_local_paths(diff_proc.stdout.strip())
    summary = status or diff_stat or "no tracked changes"
    return {
        "sha": sha,
        "initialized": (repo / ".git").exists(),
        "commit_created": False,
        "root": repo.name,
        "status_short": status,
        "diff_stat": diff_stat,
        "diff_summary": summary,
    }


def assemble_c01(
    report: dict[str, Any],
    *,
    commands: list[dict[str, Any]],
    git_info: dict[str, Any],
    inspect_command: dict[str, Any],
) -> dict[str, Any]:
    manifest = report["manifest"]
    failures: list[str] = []
    blockers: list[str] = []
    if report["status"] == "fail":
        failures.append("local memory limit was not respected")
    for row in commands:
        if row["exit_code"] != 0:
            blockers.append(f"{row['command']} exited {row['exit_code']}")
    status = "fail" if failures or blockers else report["status"]
    return {
        "step": "C01",
        "status": status,
        "generated_at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "git": git_info,
        "environment": fingerprint(),
        "commands": [*commands, inspect_command],
        "official_manifest_excerpt": manifest,
        "manifest_excerpt_is_full_file": True,
        "memory_limits_respected": report["memory"]["limits_respected"],
        "memory": report["memory"],
        "read_mode": report["read_mode"],
        "stage": report["stage"],
        "panel_id": report["panel_id"],
        "context_labels": report["context_labels"],
        "context_label_source": report["context_label_source"],
        "n_genes": report["n_genes"],
        "target_count": report["target_count"],
        "gene_order_sha256": report["gene_order_sha256"],
        "gene_order_head": report["gene_order_head"],
        "gene_order_tail": report["gene_order_tail"],
        "gene_id_alignment": report["gene_id_alignment"],
        "files": report["files"],
        "archive": report["archive"],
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
                "target_labels_observed": ctx["target_labels_observed"],
                "n_ntc_ids_observed": ctx["n_ntc_ids_observed"],
                "sha256": ctx["sha256"],
            }
            for ctx in report["contexts"]
        ],
        "warnings": report["warnings"],
        "phase_switch": report["phase_switch"],
        "ground_truth_loaded": False,
        "duration_s": report["duration_s"],
        "resources": {
            "peak_rss_bytes": report["memory"]["peak_rss_bytes"],
            "ram_limit_bytes": report["memory"]["ram_limit_bytes"],
            "duration_s": report["duration_s"],
            "gpu_hours": 0,
            "cost_usd": 0,
        },
        "artifacts": {
            "controls_report": "reports/controls_A_B_C.json",
            "source_manifest": "data/manifests/validation.json",
            "control_stats_cache": "data/cache/validation_control_stats.json",
        },
        "diff_summary": git_info["diff_summary"],
        "failures": failures,
        "blockers": blockers,
        "next_step": (
            "C02: tiny engineering fixture with a mock predictor, CSR chunk writer, "
            "and vcc26 smoke --fixture tiny. Do not build 360,000 cells on this machine."
        ),
    }


def write_c01(
    path: Path,
    report: dict[str, Any],
    *,
    repo: Path,
    inspect_command: dict[str, Any],
) -> dict[str, Any]:
    document = assemble_c01(
        report,
        commands=capture_commands(),
        git_info=capture_git(repo),
        inspect_command=inspect_command,
    )
    write_public_json(path, document)
    return document
