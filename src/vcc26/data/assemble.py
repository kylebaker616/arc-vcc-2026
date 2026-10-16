"""Build C04 tables, folds, and the public report set from local licensed files."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import numpy as np

from vcc26.data.families import load_family_map, select_blocked_family
from vcc26.data.folds import assign_folds, overlap_rows
from vcc26.data.hashing import file_hash
from vcc26.data.jiang_de import load_jiang_contexts
from vcc26.data.programs import fit_train_projection
from vcc26.data.replogle_bulk import load_replogle_bulk
from vcc26.data.tables import ResponseTable
from vcc26.errors import DataError
from vcc26.io.controls import write_public_json

TRAIN_CONTEXTS = ("replogle_k562_essential", "replogle_rpe1_essential")


def build_tables(
    *,
    replogle_k562: Path,
    replogle_rpe1: Path,
    jiang_zip: Path,
) -> list[ResponseTable]:
    tables = [
        load_replogle_bulk(
            replogle_k562,
            dataset_id="replogle2022-k562-essential-raw-bulk",
            context_id="replogle_k562_essential",
            cell_line="K562",
        ),
        load_replogle_bulk(
            replogle_rpe1,
            dataset_id="replogle2022-rpe1-essential-raw-bulk",
            context_id="replogle_rpe1_essential",
            cell_line="RPE1",
        ),
    ]
    tables.extend(load_jiang_contexts(jiang_zip))
    return tables


def run_scientific_build(
    tables: list[ResponseTable],
    *,
    processed_dir: Path,
    report_dir: Path,
    family_path: Path | None,
    source_files: list[dict[str, Any]],
) -> dict[str, Any]:
    processed_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)
    by_id = {table.context_id: table for table in tables}
    train_targets: set[str] = set()
    for context_id in TRAIN_CONTEXTS:
        if context_id not in by_id:
            raise DataError(f"missing {context_id}")
        train_targets.update(by_id[context_id].targets)
    families, family_status = load_family_map(family_path)
    family_name, blocked = select_blocked_family(families, train_targets)
    folds = assign_folds(tables, blocked_targets=blocked)
    if family_name is None:
        folds["gene_family_block"] = {
            "status": "unavailable",
            "family_file_status": family_status,
            "reason": "no licensed gene-family map produced an eligible family",
        }
    else:
        folds["gene_family_block"] = {
            "status": "registered",
            "family": family_name,
            "n_targets": len(blocked),
            "targets": sorted(blocked),
            "family_file_status": family_status,
            "selection": "alphabetically first family with 3 to 40 training targets",
        }
    written = [table.write(processed_dir) for table in tables]
    projection_all = fit_train_projection(
        tables,
        TRAIN_CONTEXTS,
        exclude_targets=frozenset(),
        out_path=processed_dir / "projection_dev_whole_context.npz",
    )
    projection_family = None
    if blocked:
        projection_family = fit_train_projection(
            tables,
            TRAIN_CONTEXTS,
            exclude_targets=blocked,
            out_path=processed_dir / "projection_dev_never_trained_target.npz",
        )
    sealed_path = processed_dir / "sealed_fold.json"
    sealed_body = folds["sealed"].pop("body")
    write_public_json(sealed_path, sealed_body)
    folds["sealed"]["manifest"] = "data/processed/c04/sealed_fold.json"
    folds["sealed"]["manifest_sha256"] = file_hash(sealed_path)
    public_folds = json.loads(json.dumps(folds))
    public_folds["sealed"].pop("body", None)
    _write_csv(report_dir / "data_coverage.csv", _coverage_rows(tables, folds))
    _write_csv(report_dir / "fold_target_overlap.csv", overlap_rows(folds))
    _write_csv(
        report_dir / "feature_coverage.csv",
        _feature_rows(family_status, family_name, blocked, train_targets),
    )
    _write_csv(report_dir / "donor_response_memory_manifest.csv", _donor_rows(tables, folds))
    write_public_json(report_dir / "folds.json", public_folds)
    n_train = len(TRAIN_CONTEXTS)
    n_holdout = 1 if folds["development_holdout_context"] else 0
    limitations = _limitations(tables, folds, family_name)
    status = "pass" if n_train >= 2 and n_holdout >= 1 else "blocked"
    return {
        "status": status,
        "scientific_gate": status,
        "n_training_contexts": n_train,
        "n_development_holdout_contexts": n_holdout,
        "n_sealed_contexts": folds["sealed_context_count"],
        "usable_context_count": len(tables),
        "sealed_independent_confirmation": folds["sealed_independent_confirmation"],
        "holdout_labels_in_training": False,
        "w1_reads_response_files": False,
        "limitations": limitations,
        "artifacts": {
            "tables": written,
            "projection_dev_whole_context": projection_all,
            "projection_dev_never_trained_target": projection_family,
        },
        "folds": public_folds,
        "source_files": source_files,
        "missing_gene_rates": _missing_rates(tables),
    }


def _coverage_rows(tables: list[ResponseTable], folds: dict[str, Any]) -> list[dict[str, Any]]:
    assignment = {}
    for context_id in folds["training_contexts"]:
        assignment[context_id] = "train"
    assignment[folds["development_holdout_context"]] = "development_holdout"
    for context_id in folds["excluded_not_independent"]:
        assignment[context_id] = "excluded_not_independent"
    rows = []
    train_genes = set()
    for context_id in folds["training_contexts"]:
        train_genes.update(next(table.genes for table in tables if table.context_id == context_id))
    sealed_ids = _sealed_ids(tables, folds)
    for table in tables:
        role = assignment.get(table.context_id)
        if role is None and table.context_id in sealed_ids:
            role = "sealed"
        elif role is None:
            role = "unassigned"
        genes = set(table.genes)
        missing = 1.0 - (len(genes & train_genes) / len(train_genes) if train_genes else np.nan)
        observed = np.isfinite(table.knockdown_efficiency_observed_or_null)
        rows.append(
            {
                "context_id": table.context_id,
                "dataset_id": table.dataset_id,
                "cell_line": table.cell_line,
                "fold_assignment": role,
                "source_role": table.source_role,
                "modality": table.modality,
                "source_assay": table.source_assay,
                "flex": table.flex,
                "license": table.license_id,
                "license_status": table.license_status,
                "n_observations": table.n_observations,
                "n_targets": len(table.targets),
                "n_guides": len(set(table.guide_id)),
                "n_genes_measured": int(np.isfinite(table.logfc).any(axis=0).sum()),
                "missing_gene_rate_vs_train_union": round(float(missing), 6),
                "knockdown_observed_fraction": round(float(observed.mean()), 6),
                "median_umi_available": bool(np.isfinite(table.median_umi).any()),
                "cell_count_available": bool(np.isfinite(table.cell_count).any()),
                "de_method": table.de_method or "",
                "response_representation": table.response_representation,
                "control_method": table.control_method,
                "modalities_combined": table.modalities_combined,
                "independent_context": table.independent_context,
                "selection_inspected": role != "sealed",
                "notes": table.notes,
            }
        )
    return rows


def _sealed_ids(tables: list[ResponseTable], folds: dict[str, Any]) -> set[str]:
    known = set(folds["training_contexts"])
    known.add(folds["development_holdout_context"])
    known.update(folds["excluded_not_independent"])
    return {
        table.context_id
        for table in tables
        if table.context_id.startswith("jiang_")
        and table.independent_context
        and table.context_id not in known
    }


def _feature_rows(
    family_status: str,
    family_name: str | None,
    blocked: frozenset[str],
    train_targets: set[str],
) -> list[dict[str, Any]]:
    joined = len(blocked)
    considered = len(train_targets)
    rate = joined / considered if considered else ""
    return [
        {
            "feature_id": "depmap_crispr_gene_effect",
            "provenance": "https://depmap.org/portal/download/",
            "license": "CC-BY-4.0",
            "license_status": "clear_upstream_not_downloaded",
            "local_file": "",
            "target_join_rate": "",
            "n_targets_joined": 0,
            "n_targets_considered": considered,
            "novel_target_family_overlap": "",
            "notes": "Functional dependency matrix was not downloaded in C04.",
        },
        {
            "feature_id": "hgnc_gene_group",
            "provenance": "https://www.genenames.org/download/statistics-and-files/",
            "license": "HGNC public-use policy: no restrictions on access or use",
            "license_status": family_status,
            "local_file": "",
            "target_join_rate": rate,
            "n_targets_joined": joined,
            "n_targets_considered": considered,
            "novel_target_family_overlap": family_name or "",
            "notes": (
                "Used only when the file states CC0, Creative Commons, public domain, "
                "or the HGNC no-restrictions policy. "
                + (f"Blocked family: {family_name}." if family_name else "No family blocked.")
            ),
        },
    ]


def _donor_rows(tables: list[ResponseTable], folds: dict[str, Any]) -> list[dict[str, Any]]:
    """Train-fold observations only. Held-out contexts are not memory rows."""

    allowed = set(folds["training_contexts"])
    rows = []
    for table in tables:
        if table.context_id not in allowed:
            continue
        counts: dict[str, int] = {}
        for target in table.target_gene:
            counts[target] = counts.get(target, 0) + 1
        for target, count in sorted(counts.items()):
            rows.append(
                {
                    "fold_id": "dev_whole_context",
                    "dataset_id": table.dataset_id,
                    "context_id": table.context_id,
                    "target_gene": target,
                    "n_guide_or_replicate_observations": count,
                    "assay_modality": f"{table.modality}|{table.source_assay}",
                    "response_representation": table.response_representation,
                    "covers_validation_target": "",
                    "global_novel_target": False,
                    "gene_axis": table.context_id,
                    "n_genes": len(table.genes),
                    "license": table.license_id,
                    "eligible_for_w2r_train_memory": True,
                    "held_out_labels_included": False,
                }
            )
    return rows


def _missing_rates(tables: list[ResponseTable]) -> list[dict[str, Any]]:
    rows = []
    for table in tables:
        missing = np.isnan(table.logfc).mean(axis=0)
        rows.append(
            {
                "context_id": table.context_id,
                "fraction_genes_with_any_missing": round(float((missing > 0).mean()), 6),
                "mean_missing_fraction_across_genes": round(float(missing.mean()), 6),
            }
        )
    return rows


def _limitations(
    tables: list[ResponseTable],
    folds: dict[str, Any],
    family_name: str | None,
) -> list[str]:
    notes = [
        "Training labels are Replogle essential-screen CPM log2 fold changes.",
        "The development holdout is a Jiang Parse cytokine-stimulated cell line. "
        "Its labels are author Mixscale log2 fold changes, not CPM, and were not used in training.",
        "Guide efficiency is recorded only where Replogle published pct_expr. "
        "Jiang values are null.",
        "median_umi is null. Replogle UMI_count_unfiltered is not a median, "
        "and Jiang does not report it.",
        "Single-cell detection rates are unavailable from these processed tables.",
        "Jiang K562 is excluded from the independent holdout because the cell line "
        "matches training.",
        "The 15.48 GB Arc 2025 H1 count matrix was not downloaded. The third-party v0.2.0 "
        "reference was not copied into training or into the primary holdout.",
        "Nadig HepG2 and Jurkat single-cell files were not downloaded. Their copyright "
        "license is not stated on the GEO FTP listing.",
        "Official validation pert_counts.csv is not mounted, so validation-target "
        "coverage is blank.",
        "W1 and the decoder do not read these response files. Only a future audited W2-R "
        "branch may read the train-fold donor manifest.",
        "Sealed Jiang contexts are registered by hash and were not used to choose a model.",
    ]
    if family_name is None:
        notes.append("Gene-family-blocked never-trained targets are unavailable.")
    else:
        notes.append(f"Never-trained targets are the frozen family {family_name}.")
    if folds["sealed_independent_confirmation"] != "registered_not_inspected":
        notes.append("Sealed independent confirmation is unavailable.")
    if len(tables) < 4:
        notes.append("Fewer than four usable contexts.")
    return notes


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fieldnames = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
