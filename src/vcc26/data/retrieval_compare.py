"""Train-only same-target retrieval. Development labels are not a fit argument.

The essential-only arm uses the frozen C04 donor profiles. The GWPS arm may add
one K562 day-8 donor. Both arms share the essential-context template at
evaluation. The count decoder is not called.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from vcc26.errors import DataError

MIN_SHARED_GENES = 50
LAMBDAS = (0.0, 0.25, 0.5, 0.75, 1.0)
ALPHAS = (0.0, 0.5, 1.0)


@dataclass
class ProfileSet:
    """One context. ``matrix`` rows follow ``targets`` and columns follow ``genes``."""

    context_id: str
    genes: tuple[str, ...]
    targets: tuple[str, ...]
    matrix: np.ndarray

    def __post_init__(self) -> None:
        if self.context_id.startswith("jiang_") and self.context_id != "jiang_a549":
            raise DataError(f"retrieval refuses sealed or excluded context {self.context_id}")
        matrix = np.asarray(self.matrix, dtype=np.float64)
        if matrix.shape != (len(self.targets), len(self.genes)):
            raise DataError(f"{self.context_id} profile matrix does not match its labels")
        if len(set(self.genes)) != len(self.genes):
            raise DataError(f"{self.context_id} gene axis is not unique")
        object.__setattr__(self, "matrix", matrix)
        row_index = {target: index for index, target in enumerate(self.targets)}
        object.__setattr__(self, "_row", row_index)

    def row(self, target: str) -> np.ndarray | None:
        index = self._row.get(target)
        if index is None:
            return None
        return self.matrix[index]


def align_vector(
    values: np.ndarray,
    source_genes: tuple[str, ...],
    axis: tuple[str, ...],
) -> np.ndarray:
    if values.shape != (len(source_genes),):
        raise DataError("alignment vector does not match its gene axis")
    out = np.full(len(axis), np.nan, dtype=np.float64)
    index = {gene: position for position, gene in enumerate(source_genes)}
    for position, gene in enumerate(axis):
        source = index.get(gene)
        if source is not None:
            out[position] = values[source]
    return out


def align_matrix(profile: ProfileSet, axis: tuple[str, ...]) -> np.ndarray:
    out = np.full((len(profile.targets), len(axis)), np.nan, dtype=np.float64)
    index = {gene: position for position, gene in enumerate(profile.genes)}
    for position, gene in enumerate(axis):
        source = index.get(gene)
        if source is not None:
            out[:, position] = profile.matrix[:, source]
    return out


def mean_template(profiles: list[ProfileSet], axis: tuple[str, ...]) -> np.ndarray:
    if not profiles:
        raise DataError("a template needs at least one training profile set")
    blocks = [align_matrix(profile, axis) for profile in profiles]
    with np.errstate(all="ignore"):
        return np.nanmean(np.vstack(blocks), axis=0)


def fit_shrinkage(
    donors: list[ProfileSet],
    *,
    gwps: ProfileSet | None,
    holdout_context_ids: tuple[str, ...],
) -> dict[str, float]:
    """Pick global donor weight and shrinkage on training contexts only."""

    _refuse_development_donors(donors, gwps)
    by_id = {profile.context_id: profile for profile in donors}
    if set(holdout_context_ids) - set(by_id):
        raise DataError("shrinkage holdouts must be essential training contexts")
    if len(holdout_context_ids) < 1:
        raise DataError("shrinkage needs a training holdout")
    alphas = (0.0,) if gwps is None else ALPHAS
    best: tuple[tuple[float, float, float], dict[str, float]] | None = None
    for alpha in alphas:
        for lam in LAMBDAS:
            scores = [
                _holdout_score(by_id, gwps, held_out, alpha, lam)
                for held_out in holdout_context_ids
            ]
            usable = [score for score in scores if score is not None]
            if not usable:
                continue
            mean_score = float(np.mean(usable))
            # Higher score wins. Equal scores keep the smaller GWPS weight and shrinkage.
            key = (mean_score, -alpha, -lam)
            chosen = {"alpha": alpha, "lambda": lam, "loo_mean_residual_pearson": mean_score}
            if best is None or key > best[0]:
                best = (key, chosen)
    if best is None:
        raise DataError("shrinkage grid produced no finite training score")
    return best[1]


def predict_context(
    truth: ProfileSet,
    donors: list[ProfileSet],
    *,
    gwps: ProfileSet | None,
    template_profiles: list[ProfileSet],
    alpha: float,
    lam: float,
) -> dict[str, np.ndarray]:
    """Predict every truth target. ``truth.matrix`` is not read."""

    axis = truth.genes
    template = mean_template(template_profiles, axis)
    aligned = [
        (
            align_matrix(profile, axis),
            {target: index for index, target in enumerate(profile.targets)},
        )
        for profile in donors
    ]
    gwps_aligned = None if gwps is None else align_matrix(gwps, axis)
    gwps_index = None
    if gwps is not None:
        gwps_index = {target: index for index, target in enumerate(gwps.targets)}
    predictions = {}
    for target in truth.targets:
        essential = _essential_row(aligned, target)
        gwps_row = _indexed_row(gwps_aligned, gwps_index, target)
        mix = _donor_mix(essential, gwps_row, alpha)
        predictions[target] = _shrink(mix, template, lam)
    return predictions


def shared_pair_rows(
    truth: ProfileSet,
    left: dict[str, np.ndarray],
    right: dict[str, np.ndarray],
    template: np.ndarray,
) -> list[dict[str, float | str | None]]:
    """Score both predictions on the genes where truth and both predictions are finite."""

    rows = []
    truth_index = {target: index for index, target in enumerate(truth.targets)}
    for target in truth.targets:
        observed = truth.matrix[truth_index[target]]
        pred_left = left[target]
        pred_right = right[target]
        mask = (
            np.isfinite(observed)
            & np.isfinite(pred_left)
            & np.isfinite(pred_right)
            & np.isfinite(template)
        )
        rows.append(
            {
                "target": target,
                "n_genes": int(mask.sum()),
                "residual_pearson_left": _pearson_mask(
                    pred_left - template, observed - template, mask
                ),
                "residual_pearson_right": _pearson_mask(
                    pred_right - template, observed - template, mask
                ),
                "sign_agreement_left": _sign_mask(pred_left - template, observed - template, mask),
                "sign_agreement_right": _sign_mask(
                    pred_right - template, observed - template, mask
                ),
                "mean_abs_left": _mean_abs_mask(pred_left - template, mask),
                "mean_abs_right": _mean_abs_mask(pred_right - template, mask),
                "mean_abs_truth": _mean_abs_mask(observed - template, mask),
            }
        )
    return rows


def score_predictions(
    truth: ProfileSet,
    predictions: dict[str, np.ndarray],
    template: np.ndarray,
) -> list[dict[str, float | str | None]]:
    rows = []
    truth_index = {target: index for index, target in enumerate(truth.targets)}
    for target, prediction in predictions.items():
        observed = truth.matrix[truth_index[target]]
        residual_pred = prediction - template
        residual_obs = observed - template
        rows.append(
            {
                "target": target,
                "pearson": _pearson(prediction, observed),
                "residual_pearson": _pearson(residual_pred, residual_obs),
                "sign_agreement": _sign_agreement(residual_pred, residual_obs),
                "n_genes": _finite_pairs(prediction, observed),
            }
        )
    return rows


def paired_residual_delta(
    left: list[dict[str, float | str | None]],
    right: list[dict[str, float | str | None]],
) -> dict[str, float | int | None]:
    by_right = {row["target"]: row for row in right}
    deltas = []
    for row in left:
        other = by_right.get(row["target"])
        if other is None:
            continue
        a = row["residual_pearson"]
        b = other["residual_pearson"]
        if a is None or b is None:
            continue
        deltas.append(float(b) - float(a))
    if not deltas:
        return {
            "n_paired_targets": 0,
            "mean_paired_delta": None,
            "fraction_targets_improved": None,
        }
    array = np.asarray(deltas, dtype=np.float64)
    return {
        "n_paired_targets": int(array.size),
        "mean_paired_delta": float(array.mean()),
        "fraction_targets_improved": float(np.mean(array > 0)),
    }


def _holdout_score(
    by_id: dict[str, ProfileSet],
    gwps: ProfileSet | None,
    held_out: str,
    alpha: float,
    lam: float,
) -> float | None:
    truth = by_id[held_out]
    sources = [profile for context_id, profile in by_id.items() if context_id != held_out]
    predictions = predict_context(
        truth,
        sources,
        gwps=gwps,
        template_profiles=sources,
        alpha=alpha,
        lam=lam,
    )
    template = mean_template(sources, truth.genes)
    scored = [
        row["residual_pearson"]
        for row in score_predictions(truth, predictions, template)
        if row["residual_pearson"] is not None
    ]
    if not scored:
        return None
    return float(np.mean(np.asarray(scored, dtype=np.float64)))


def _essential_row(
    aligned: list[tuple[np.ndarray, dict[str, int]]],
    target: str,
) -> np.ndarray | None:
    rows = []
    for matrix, index in aligned:
        position = index.get(target)
        if position is None:
            continue
        rows.append(matrix[position])
    if not rows:
        return None
    with np.errstate(all="ignore"):
        return np.nanmean(np.vstack(rows), axis=0)


def _indexed_row(
    matrix: np.ndarray | None,
    index: dict[str, int] | None,
    target: str,
) -> np.ndarray | None:
    if matrix is None or index is None or target not in index:
        return None
    return matrix[index[target]]


def _donor_mix(
    essential: np.ndarray | None,
    gwps_row: np.ndarray | None,
    alpha: float,
) -> np.ndarray | None:
    if alpha <= 0 or gwps_row is None:
        return essential
    if essential is None:
        return gwps_row
    both = np.isfinite(essential) & np.isfinite(gwps_row)
    only_essential = np.isfinite(essential) & ~np.isfinite(gwps_row)
    only_gwps = np.isfinite(gwps_row) & ~np.isfinite(essential)
    mixed = np.full(essential.shape, np.nan, dtype=np.float64)
    mixed[both] = (1.0 - alpha) * essential[both] + alpha * gwps_row[both]
    mixed[only_essential] = essential[only_essential]
    mixed[only_gwps] = gwps_row[only_gwps]
    return mixed


def _shrink(mix: np.ndarray | None, template: np.ndarray, lam: float) -> np.ndarray:
    if mix is None:
        return template.copy()
    prediction = np.full(mix.shape, np.nan, dtype=np.float64)
    finite = np.isfinite(mix)
    values = mix[finite]
    templ = template[finite]
    usable = np.isfinite(templ)
    values = values.copy()
    values[usable] = (1.0 - lam) * values[usable] + lam * templ[usable]
    prediction[finite] = values
    return prediction


def _pearson(left: np.ndarray, right: np.ndarray) -> float | None:
    mask = np.isfinite(left) & np.isfinite(right)
    return _pearson_mask(left, right, mask)


def _pearson_mask(left: np.ndarray, right: np.ndarray, mask: np.ndarray) -> float | None:
    if int(mask.sum()) < MIN_SHARED_GENES:
        return None
    x = left[mask]
    y = right[mask]
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        return None
    if float(np.std(x)) == 0.0 or float(np.std(y)) == 0.0:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def _sign_mask(left: np.ndarray, right: np.ndarray, mask: np.ndarray) -> float | None:
    usable = mask & (left != 0) & (right != 0)
    if int(usable.sum()) < MIN_SHARED_GENES:
        return None
    return float(np.mean(np.sign(left[usable]) == np.sign(right[usable])))


def _mean_abs_mask(values: np.ndarray, mask: np.ndarray) -> float | None:
    if int(mask.sum()) < MIN_SHARED_GENES:
        return None
    return float(np.mean(np.abs(values[mask])))


def _sign_agreement(left: np.ndarray, right: np.ndarray) -> float | None:
    mask = np.isfinite(left) & np.isfinite(right) & (left != 0) & (right != 0)
    if int(mask.sum()) < MIN_SHARED_GENES:
        return None
    return float(np.mean(np.sign(left[mask]) == np.sign(right[mask])))


def _finite_pairs(left: np.ndarray, right: np.ndarray) -> int:
    return int(np.sum(np.isfinite(left) & np.isfinite(right)))


# K562 essential (day 6) and K562 genome-wide (day 8) are one biological cell
# context. A K562 holdout that keeps the other K562 screen as a donor is not
# leave-one-context-out.
CELL_LINES = {
    "replogle_k562_essential": "K562",
    "replogle_k562_gwps": "K562",
    "replogle_rpe1_essential": "RPE1",
}


def cell_line(context_id: str) -> str:
    try:
        return CELL_LINES[context_id]
    except KeyError as exc:
        raise DataError(
            f"{context_id} has no biological cell-line group; "
            "K562 essential and K562 genome-wide are both K562"
        ) from exc


def source_only_loo(
    donors: list[ProfileSet],
    *,
    gwps: ProfileSet | None,
    alpha: float,
    lam: float,
    group_same_cell_line: bool,
) -> dict[str, object]:
    """Mean residual Pearson when each essential context is held out.

    ``group_same_cell_line=False`` is the published C04B protocol: K562
    genome-wide stays available while K562 essential is held out.
    ``group_same_cell_line=True`` drops every donor from that cell line,
    including the genome-wide screen.
    """

    _refuse_development_donors(donors, gwps)
    per_holdout = []
    for held_out in tuple(profile.context_id for profile in donors):
        held_line = cell_line(held_out)
        sources = []
        for profile in donors:
            if profile.context_id == held_out:
                continue
            if group_same_cell_line and cell_line(profile.context_id) == held_line:
                continue
            sources.append(profile)
        use_gwps = gwps
        if (
            gwps is not None
            and group_same_cell_line
            and cell_line(gwps.context_id) == held_line
        ):
            use_gwps = None
        if group_same_cell_line:
            for source in sources:
                if cell_line(source.context_id) == held_line:
                    raise DataError("grouped holdout kept a same-cell-line donor")
            if use_gwps is not None and cell_line(use_gwps.context_id) == held_line:
                raise DataError("grouped holdout kept a same-cell-line GWPS donor")
        truth = next(profile for profile in donors if profile.context_id == held_out)
        template_profiles = list(sources)
        if not template_profiles and use_gwps is not None:
            template_profiles = [use_gwps]
        score = None
        n_scored = 0
        if template_profiles:
            predictions = predict_context(
                truth,
                sources,
                gwps=use_gwps,
                template_profiles=template_profiles,
                alpha=alpha,
                lam=lam,
            )
            template = mean_template(template_profiles, truth.genes)
            scored = [
                row["residual_pearson"]
                for row in score_predictions(truth, predictions, template)
                if row["residual_pearson"] is not None
            ]
            n_scored = len(scored)
            if scored:
                score = float(np.mean(np.asarray(scored, dtype=np.float64)))
        per_holdout.append(
            {
                "held_out": held_out,
                "cell_line": held_line,
                "donors_used": [profile.context_id for profile in sources],
                "gwps_used": use_gwps is not None,
                "n_scored_targets": n_scored,
                "mean_residual_pearson": score,
            }
        )
    usable = [
        float(row["mean_residual_pearson"])
        for row in per_holdout
        if row["mean_residual_pearson"] is not None
    ]
    mean_score = float(np.mean(np.asarray(usable, dtype=np.float64))) if usable else None
    return {
        "group_same_cell_line": group_same_cell_line,
        "alpha": alpha,
        "lambda": lam,
        "mean_residual_pearson": mean_score,
        "per_holdout": per_holdout,
        "development_labels_used": False,
    }


def _refuse_development_donors(donors: list[ProfileSet], gwps: ProfileSet | None) -> None:
    for profile in donors:
        if profile.context_id.startswith("jiang_"):
            raise DataError("shrinkage fitting refuses Jiang labels")
    if gwps is not None and gwps.context_id.startswith("jiang_"):
        raise DataError("GWPS donor cannot be a Jiang context")
