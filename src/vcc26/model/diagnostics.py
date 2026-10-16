"""Held-out response diagnostics. These are not the official six Flex metrics.

Truth enters only here. Quartile edges and retrieval ranks are not returned to
the fitting functions.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from vcc26.model.w1 import SEED, ContextMatrix, FittedBaseline, align_vector
from vcc26.seed import rng

MIN_GENES = 50
N_BOOTSTRAP = 200
OFFICIAL_COMPONENTS = ("PDS", "EXPR", "JAC", "NMAE", "FID", "REACH")


def official_flex_scores() -> dict[str, Any]:
    """Jiang Mixscale profiles do not support the 10x Flex six-metric score."""

    return {
        "official_metric": False,
        "panel": "not_the_official_300_target_10x_flex_panel",
        "score": {name: None for name in OFFICIAL_COMPONENTS},
        "scaled_aggregate": None,
        "reason": (
            "Jiang A549 labels are author Mixscale log2 fold changes, not 10x Flex "
            "counts. The development panel has 218 targets, not 300. Cell-level "
            "counts and official reference anchors are absent, so PDS, EXPR, JAC, "
            "NMAE, FID, and REACH are not computed."
        ),
    }


def evaluate_models(
    models: dict[str, FittedBaseline],
    truth: ContextMatrix,
    *,
    train_targets: set[str],
    template_genes: tuple[str, ...],
    template: np.ndarray,
    proxy: str = "jiang_mixscale_log2fc_versus_replogle_cpm_log2fc",
    model_names: tuple[str, ...] = ("B0", "B1", "B2", "B3", "W1"),
    min_genes: int = MIN_GENES,
    n_bootstrap: int = N_BOOTSTRAP,
    seed: int = SEED,
) -> dict[str, Any]:
    """Score each model on one context. ``template`` is train-only."""

    template_on_truth = align_vector(template, template_genes, truth.genes)
    per_model = []
    summaries = []
    draw = rng(seed)
    for name in model_names:
        model = models[name]
        predicted = np.vstack(
            [
                align_vector(model.predict(target), model.genes, truth.genes)
                for target in truth.targets
            ]
        )
        rows = _target_rows(
            truth.targets,
            truth.matrix,
            predicted,
            template_on_truth,
            train_targets,
            min_genes,
        )
        retrieval = _inverse_ranks(rows, min_genes)
        for row, rank_info in zip(rows, retrieval, strict=True):
            row["model"] = name
            row["inverse_rank"] = rank_info["inverse_rank"]
            row["retrieval_rank"] = rank_info["rank"]
            row["official_metric"] = False
            per_model.append(row)
        for stratum in ("all", "seen", "unseen"):
            summaries.append(_summarize(name, stratum, rows, n_bootstrap, draw))
        summaries.extend(_quartiles(name, rows, n_bootstrap, draw))
    return {
        "official_metric": False,
        "proxy": proxy,
        "scale_comparable": False,
        "template": "frozen_train_only_projection_center",
        "summaries": summaries,
        "per_target": per_model,
        "official_six_metric_10x_flex": official_flex_scores(),
    }


def _target_rows(
    targets: tuple[str, ...],
    truth: np.ndarray,
    predicted: np.ndarray,
    template: np.ndarray,
    train_targets: set[str],
    min_genes: int,
) -> list[dict[str, Any]]:
    rows = []
    for index, target in enumerate(targets):
        observed = truth[index]
        pred = predicted[index]
        mask = np.isfinite(observed) & np.isfinite(pred) & np.isfinite(template)
        residual_pred = pred - template
        residual_obs = observed - template
        mean_abs_pred = _mean_abs(residual_pred, mask, min_genes)
        mean_abs_truth = _mean_abs(residual_obs, mask, min_genes)
        gap = None
        if mean_abs_pred is not None and mean_abs_truth is not None:
            gap = abs(mean_abs_pred - mean_abs_truth)
        rows.append(
            {
                "target": target,
                "stratum": "seen" if target in train_targets else "unseen",
                "n_genes": int(mask.sum()),
                "response_pearson": _pearson(pred, observed, mask, min_genes),
                "residual_pearson": _pearson(residual_pred, residual_obs, mask, min_genes),
                "sign_agreement": _sign(residual_pred, residual_obs, mask, min_genes),
                "residual_cosine": _cosine(residual_pred, residual_obs, mask, min_genes),
                "mean_abs_prediction": mean_abs_pred,
                "mean_abs_truth": mean_abs_truth,
                "amplitude_gap": gap,
                "residual_prediction": residual_pred,
                "residual_truth": residual_obs,
                "mask": mask,
            }
        )
    return rows


def _summarize(
    model: str,
    stratum: str,
    rows: list[dict[str, Any]],
    n_bootstrap: int,
    draw: np.random.Generator,
) -> dict[str, Any]:
    chosen = rows if stratum == "all" else [row for row in rows if row["stratum"] == stratum]
    residual = _finite_metric(chosen, "residual_pearson")
    response = _finite_metric(chosen, "response_pearson")
    signs = _finite_metric(chosen, "sign_agreement")
    cosines = _finite_metric(chosen, "residual_cosine")
    gaps = [float(row["amplitude_gap"]) for row in chosen if row["amplitude_gap"] is not None]
    ranks = [float(row["inverse_rank"]) for row in chosen if row.get("inverse_rank") is not None]
    return {
        "model": model,
        "stratum": stratum,
        "n_targets": len(chosen),
        "n_scored_response_pearson": len(response),
        "response_pearson_mean": _mean(response),
        "response_pearson_bootstrap": _bootstrap(response, n_bootstrap, draw),
        "n_scored_residual_pearson": len(residual),
        "residual_pearson_mean": _mean(residual),
        "residual_pearson_bootstrap": _bootstrap(residual, n_bootstrap, draw),
        "sign_agreement_mean": _mean(signs),
        "residual_cosine_mean": _mean(cosines),
        "magnitude_pearson": _magnitude_pearson(chosen),
        "mean_inverse_rank": _mean(ranks),
        "mean_abs_amplitude_gap": _mean(gaps),
        "official_metric": False,
    }


def _quartiles(
    model: str,
    rows: list[dict[str, Any]],
    n_bootstrap: int,
    draw: np.random.Generator,
) -> list[dict[str, Any]]:
    """Bin by held-out response magnitude. The bins are not model features."""

    usable = [row for row in rows if row["mean_abs_truth"] is not None]
    if len(usable) < 4:
        return []
    magnitudes = np.asarray([float(row["mean_abs_truth"]) for row in usable], dtype=np.float64)
    labels = _quartile_labels(magnitudes)
    summaries = []
    for quartile in (1, 2, 3, 4):
        group = [row for row, label in zip(usable, labels, strict=True) if label == quartile]
        residual = [
            float(row["residual_pearson"]) for row in group if row["residual_pearson"] is not None
        ]
        summaries.append(
            {
                "model": model,
                "stratum": f"magnitude_quartile_{quartile}",
                "quartile_source": "held_out_mean_absolute_residual_evaluator_only",
                "n_targets": len(group),
                "n_scored_residual_pearson": len(residual),
                "residual_pearson_mean": _mean(residual),
                "residual_pearson_bootstrap": _bootstrap(residual, n_bootstrap, draw),
                "sign_agreement_mean": _mean(_finite_metric(group, "sign_agreement")),
                "magnitude_pearson": _magnitude_pearson(group),
                "official_metric": False,
            }
        )
    return summaries


def _inverse_ranks(rows: list[dict[str, Any]], min_genes: int) -> list[dict[str, float | None]]:
    n_rows = len(rows)
    scores = np.full((n_rows, n_rows), np.nan, dtype=np.float64)
    predicted = np.vstack([row["residual_prediction"] for row in rows])
    for left in range(n_rows):
        truth = rows[left]["residual_truth"]
        finite_truth = np.isfinite(truth)
        if int(finite_truth.sum()) < min_genes:
            continue
        sub_truth = truth[finite_truth]
        sub_pred = predicted[:, finite_truth]
        valid = np.isfinite(sub_pred)
        masked_pred = np.where(valid, sub_pred, 0.0)
        masked_truth = np.where(valid, sub_truth, 0.0)
        counts = valid.sum(axis=1)
        dots = np.sum(masked_pred * masked_truth, axis=1)
        norm_pred = np.sqrt(np.sum(masked_pred * masked_pred, axis=1))
        norm_truth = np.sqrt(np.sum(masked_truth * masked_truth, axis=1))
        usable = (counts >= min_genes) & (norm_pred > 0.0) & (norm_truth > 0.0)
        row_scores = np.full(n_rows, np.nan, dtype=np.float64)
        row_scores[usable] = dots[usable] / (norm_pred[usable] * norm_truth[usable])
        scores[left] = row_scores
    ranked = []
    for index in range(n_rows):
        self_score = scores[index, index]
        if not np.isfinite(self_score):
            ranked.append({"rank": None, "inverse_rank": None})
            continue
        row = scores[index]
        finite = np.isfinite(row)
        greater = int(np.sum(finite & (row > self_score)))
        ties = int(np.sum(finite & (row == self_score))) - 1
        rank = greater + ties / 2.0 + 1.0
        ranked.append({"rank": rank, "inverse_rank": 1.0 / rank})
    return ranked


def _quartile_labels(values: np.ndarray) -> np.ndarray:
    order = np.argsort(values, kind="mergesort")
    labels = np.empty(values.size, dtype=int)
    count = values.size
    for rank, index in enumerate(order):
        labels[index] = min(4, int(rank * 4 / count) + 1)
    return labels


def _magnitude_pearson(rows: list[dict[str, Any]]) -> float | None:
    pairs = [
        (float(row["mean_abs_prediction"]), float(row["mean_abs_truth"]))
        for row in rows
        if row["mean_abs_prediction"] is not None and row["mean_abs_truth"] is not None
    ]
    if len(pairs) < 3:
        return None
    left = np.asarray([item[0] for item in pairs], dtype=np.float64)
    right = np.asarray([item[1] for item in pairs], dtype=np.float64)
    if float(np.std(left)) == 0.0 or float(np.std(right)) == 0.0:
        return None
    return float(np.corrcoef(left, right)[0, 1])


def _bootstrap(
    values: list[float],
    n_bootstrap: int,
    draw: np.random.Generator,
) -> dict[str, float | int | None]:
    if not values:
        return {"n": 0, "mean": None, "p05": None, "p50": None, "p95": None}
    array = np.asarray(values, dtype=np.float64)
    if array.size == 1 or n_bootstrap < 1:
        mean = float(array.mean())
        return {"n": int(array.size), "mean": mean, "p05": mean, "p50": mean, "p95": mean}
    draws = np.empty(n_bootstrap, dtype=np.float64)
    for index in range(n_bootstrap):
        draws[index] = float(draw.choice(array, size=array.size, replace=True).mean())
    return {
        "n": int(array.size),
        "mean": float(array.mean()),
        "p05": float(np.quantile(draws, 0.05)),
        "p50": float(np.quantile(draws, 0.50)),
        "p95": float(np.quantile(draws, 0.95)),
    }


def _pearson(left: np.ndarray, right: np.ndarray, mask: np.ndarray, min_genes: int) -> float | None:
    if int(mask.sum()) < min_genes:
        return None
    x = left[mask]
    y = right[mask]
    if float(np.std(x)) == 0.0 or float(np.std(y)) == 0.0:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def _sign(left: np.ndarray, right: np.ndarray, mask: np.ndarray, min_genes: int) -> float | None:
    usable = mask & (left != 0.0) & (right != 0.0)
    if int(usable.sum()) < min_genes:
        return None
    return float(np.mean(np.sign(left[usable]) == np.sign(right[usable])))


def _cosine(left: np.ndarray, right: np.ndarray, mask: np.ndarray, min_genes: int) -> float | None:
    if int(mask.sum()) < min_genes:
        return None
    return _cosine_arrays(left[mask], right[mask])


def _cosine_arrays(left: np.ndarray, right: np.ndarray) -> float | None:
    left_norm = float(np.linalg.norm(left))
    right_norm = float(np.linalg.norm(right))
    if left_norm == 0.0 or right_norm == 0.0:
        return None
    return float(np.dot(left, right) / (left_norm * right_norm))


def _mean_abs(values: np.ndarray, mask: np.ndarray, min_genes: int) -> float | None:
    if int(mask.sum()) < min_genes:
        return None
    return float(np.mean(np.abs(values[mask])))


def _finite_metric(rows: list[dict[str, Any]], key: str) -> list[float]:
    return [float(row[key]) for row in rows if row[key] is not None]


def _mean(values: list[float]) -> float | None:
    if not values:
        return None
    return float(np.mean(np.asarray(values, dtype=np.float64)))
