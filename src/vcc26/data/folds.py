"""Whole-context and context-plus-target folds. Cell-level splits are refused."""

from __future__ import annotations

import json
from typing import Any

from vcc26.data.hashing import bytes_hash
from vcc26.data.tables import ResponseTable
from vcc26.errors import DataError

SPLIT_UNITS = frozenset({"context", "context_target"})
DEV_HOLDOUT_RULE = (
    "Alphabetically first Jiang cell line other than K562. "
    "K562 is excluded because Replogle K562 is a training context."
)


def assert_split_unit(unit: str) -> None:
    if unit not in SPLIT_UNITS:
        raise DataError(
            "folds are whole cell contexts or context-plus-target pairs; "
            f"{unit} is not a permitted split"
        )


def assign_folds(
    tables: list[ResponseTable],
    *,
    blocked_targets: frozenset[str],
) -> dict[str, Any]:
    by_id = {table.context_id: table for table in tables}
    train_ids = ("replogle_k562_essential", "replogle_rpe1_essential")
    for context_id in train_ids:
        if context_id not in by_id:
            raise DataError(f"training context {context_id} is missing")
        if by_id[context_id].source_role != "response_supervision":
            raise DataError(f"{context_id} is not a response-supervision context")
    jiang_independent = tuple(
        sorted(
            table.context_id
            for table in tables
            if table.context_id.startswith("jiang_") and table.independent_context
        )
    )
    if not jiang_independent:
        raise DataError("no independent Jiang context is available for holdout")
    development = jiang_independent[0]
    sealed = jiang_independent[1:]
    if "jiang_k562" in {table.context_id for table in tables}:
        excluded = ("jiang_k562",)
    else:
        excluded = ()
    _reject_overlap(train_ids, (development, *sealed, *excluded))
    train_targets = _targets(by_id, train_ids)
    dev_targets = set(by_id[development].targets)
    never_trained = blocked_targets & train_targets
    whole = _fold(
        fold_id="dev_whole_context",
        unit="context",
        train_contexts=train_ids,
        test_contexts=(development,),
        train_targets=train_targets,
        test_targets=dev_targets,
        excluded_targets=frozenset(),
        inspected=True,
    )
    fold_list = [whole]
    if never_trained:
        fold_list.append(
            _fold(
                fold_id="dev_never_trained_target",
                unit="context_target",
                train_contexts=train_ids,
                test_contexts=train_ids,
                train_targets=train_targets - never_trained,
                test_targets=never_trained,
                excluded_targets=never_trained,
                inspected=True,
            )
        )
    sealed_fold = _sealed_fold(sealed, by_id)
    independent_count = len(train_ids) + len(jiang_independent)
    return {
        "split_policy": "whole_cell_context_and_context_target",
        "cell_split": False,
        "development_holdout_rule": DEV_HOLDOUT_RULE,
        "development_holdout_context": development,
        "training_contexts": list(train_ids),
        "sealed_context_count": len(sealed),
        "sealed_independent_confirmation": (
            "registered_not_inspected"
            if independent_count >= 4 and len(sealed) >= 1
            else "unavailable"
        ),
        "usable_context_count": len(tables),
        "usable_independent_context_count": independent_count,
        "excluded_not_independent": list(excluded),
        "folds": fold_list,
        "sealed": sealed_fold,
    }


def overlap_rows(folds: dict[str, Any]) -> list[dict[str, Any]]:
    rows = []
    for fold in folds["folds"]:
        rows.append(
            {
                "fold_id": fold["fold_id"],
                "split_unit": fold["split_unit"],
                "n_train_targets": fold["n_train_targets"],
                "n_test_targets": fold["n_test_targets"],
                "n_intersection": fold["n_intersection"],
                "n_test_only": fold["n_test_only"],
                "test_targets": " ".join(fold["test_targets"]),
                "intersection_targets": " ".join(fold["intersection_targets"]),
            }
        )
    sealed = folds["sealed"]
    rows.append(
        {
            "fold_id": sealed["fold_id"],
            "split_unit": sealed["split_unit"],
            "n_train_targets": "",
            "n_test_targets": sealed["n_test_targets"],
            "n_intersection": sealed["n_intersection_with_training_symbols_count"],
            "n_test_only": "",
            "test_targets": "",
            "intersection_targets": "",
        }
    )
    return rows


def _fold(
    *,
    fold_id: str,
    unit: str,
    train_contexts: tuple[str, ...],
    test_contexts: tuple[str, ...],
    train_targets: set[str],
    test_targets: set[str],
    excluded_targets: frozenset[str],
    inspected: bool,
) -> dict[str, Any]:
    assert_split_unit(unit)
    _reject_overlap(train_contexts, test_contexts) if unit == "context" else None
    if unit == "context_target" and not excluded_targets:
        raise DataError("a context-plus-target fold needs a non-empty excluded target set")
    if excluded_targets & train_targets:
        raise DataError("excluded targets remain inside the training target set")
    intersection = sorted(train_targets & test_targets)
    return {
        "fold_id": fold_id,
        "split_unit": unit,
        "train_contexts": list(train_contexts),
        "test_contexts": list(test_contexts),
        "excluded_targets": sorted(excluded_targets),
        "train_targets": sorted(train_targets),
        "test_targets": sorted(test_targets),
        "n_train_targets": len(train_targets),
        "n_test_targets": len(test_targets),
        "n_intersection": len(intersection),
        "n_test_only": len(test_targets - train_targets),
        "intersection_targets": intersection,
        "holdout_labels_in_training": False,
        "inspected_for_selection": inspected,
    }


def _sealed_fold(contexts: tuple[str, ...], by_id: dict[str, ResponseTable]) -> dict[str, Any]:
    if not contexts:
        payload = {"contexts": [], "targets": {}}
        return {
            "fold_id": "sealed_whole_context",
            "split_unit": "context",
            "context_count": 0,
            "n_test_targets": 0,
            "n_intersection_with_training_symbols_count": 0,
            "inspected_for_selection": False,
            "content_sha256": bytes_hash(json.dumps(payload, sort_keys=True).encode()),
            "body": payload,
        }
    body = {
        "contexts": list(contexts),
        "targets": {context_id: list(by_id[context_id].targets) for context_id in contexts},
    }
    encoded = json.dumps(body, sort_keys=True, separators=(",", ":")).encode()
    train_targets = set(by_id["replogle_k562_essential"].targets) | set(
        by_id["replogle_rpe1_essential"].targets
    )
    sealed_targets = set().union(*(set(by_id[context_id].targets) for context_id in contexts))
    return {
        "fold_id": "sealed_whole_context",
        "split_unit": "context",
        "context_count": len(contexts),
        "n_test_targets": len(sealed_targets),
        "n_intersection_with_training_symbols_count": len(sealed_targets & train_targets),
        "inspected_for_selection": False,
        "content_sha256": bytes_hash(encoded),
        "body": body,
    }


def _targets(by_id: dict[str, ResponseTable], contexts: tuple[str, ...]) -> set[str]:
    found: set[str] = set()
    for context_id in contexts:
        found.update(by_id[context_id].targets)
    return found


def _reject_overlap(train_contexts: tuple[str, ...], test_contexts: tuple[str, ...]) -> None:
    shared = set(train_contexts) & set(test_contexts)
    if shared:
        raise DataError(f"a test context is also a training context: {sorted(shared)}")
