"""Essential-only W1 baseline.

The fit uses Replogle K562 essential and RPE1 essential responses. GWPS is not
a training input. Jiang labels are not a training input. Shrinkage is chosen
by leave-one-training-context-out mean squared error, which identifies scale.
Residual correlation does not, because it is invariant to shrinkage.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from vcc26.data.hashing import bytes_hash
from vcc26.errors import DataError

SEED = 0
N_COMPONENTS = 16
LAMBDAS = (0.0, 0.25, 0.5, 0.75, 1.0)
FORMAT = "vcc26.w1_lowrank.v1"
TRAIN_CONTEXTS = ("replogle_k562_essential", "replogle_rpe1_essential")
GROUPED_LOO_TOLERANCE = 0.01
_BANNED_CHECKPOINT_KEYS = frozenset(
    {
        "logfc",
        "lfc",
        "lfc_labels",
        "perturbation_labels",
        "experimental_perturbation_response",
        "training_labels",
    }
)


@dataclass(frozen=True)
class ContextMatrix:
    """Guide-averaged logFC for one cell context. NaN means unmeasured."""

    context_id: str
    genes: tuple[str, ...]
    targets: tuple[str, ...]
    matrix: np.ndarray

    def __post_init__(self) -> None:
        if not self.context_id or not self.genes or not self.targets:
            raise DataError(f"{self.context_id or 'context'} is empty")
        if len(set(self.genes)) != len(self.genes):
            raise DataError(f"{self.context_id} gene axis is not unique")
        matrix = np.asarray(self.matrix, dtype=np.float64)
        if matrix.shape != (len(self.targets), len(self.genes)):
            raise DataError(f"{self.context_id} matrix does not match its labels")
        object.__setattr__(self, "matrix", matrix)


@dataclass(frozen=True)
class FittedBaseline:
    """One ablation. Unseen targets fall back to ``template`` except B0."""

    name: str
    kind: str
    genes: tuple[str, ...]
    template: np.ndarray
    lam: float
    targets: tuple[str, ...]
    signatures: np.ndarray

    def __post_init__(self) -> None:
        template = np.asarray(self.template, dtype=np.float64)
        signatures = np.asarray(self.signatures, dtype=np.float64)
        if template.shape != (len(self.genes),):
            raise DataError(f"{self.name} template does not match its gene axis")
        if self.targets and signatures.shape != (len(self.targets), len(self.genes)):
            raise DataError(f"{self.name} signatures do not match its targets")
        if not self.targets and signatures.size not in (0, len(self.genes)):
            if signatures.ndim != 2 or signatures.shape[1:] != (len(self.genes),):
                raise DataError(f"{self.name} has an empty target list and a bad signature")
        object.__setattr__(self, "template", template)
        object.__setattr__(self, "signatures", signatures)
        object.__setattr__(
            self,
            "_index",
            {target: index for index, target in enumerate(self.targets)},
        )

    def retuned(self, lam: float, name: str) -> FittedBaseline:
        """Same signatures at another shrinkage. This does not refit on held-out labels."""

        return FittedBaseline(
            name,
            self.kind,
            self.genes,
            self.template,
            lam,
            self.targets,
            self.signatures,
        )

    def predict(self, target: str) -> np.ndarray:
        if self.kind == "zero":
            return np.zeros(len(self.genes), dtype=np.float64)
        index = self._index.get(target)
        if index is None or self.kind == "global":
            return self.template.copy()
        raw = self.signatures[index]
        return (1.0 - self.lam) * raw + self.lam * self.template


def assert_essential_contexts(profiles: Sequence[ContextMatrix]) -> None:
    """Refuse Jiang, GWPS, and any context other than the two essential screens."""

    ids = tuple(profile.context_id for profile in profiles)
    if len(ids) != len(set(ids)):
        raise DataError("baseline fit received a duplicated context")
    for context_id in ids:
        if context_id.startswith("jiang_") or "gwps" in context_id:
            raise DataError(f"baseline fit refuses {context_id}")
    if set(ids) != set(TRAIN_CONTEXTS):
        raise DataError(
            "W1 baseline accepts only replogle_k562_essential and replogle_rpe1_essential"
        )


def align_matrix(profile: ContextMatrix, axis: tuple[str, ...]) -> np.ndarray:
    out = np.full((len(profile.targets), len(axis)), np.nan, dtype=np.float64)
    index = {gene: position for position, gene in enumerate(profile.genes)}
    for position, gene in enumerate(axis):
        source = index.get(gene)
        if source is not None:
            out[:, position] = profile.matrix[:, source]
    return out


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


def fit_loadings(centered: np.ndarray, k: int) -> np.ndarray:
    """Top-``k`` right singular vectors, shape ``(genes, k)``.

    The Gram matrix is the smaller side. Each column is signed so its largest
    absolute entry is positive.
    """

    matrix = np.asarray(centered, dtype=np.float64)
    if matrix.ndim != 2 or matrix.shape[0] < 2 or matrix.shape[1] < 2:
        raise DataError("SVD needs at least two rows and two genes")
    if not np.isfinite(matrix).all():
        raise DataError("SVD input has a missing gene; it was not filled with zero")
    n_rows, n_genes = matrix.shape
    rank = min(int(k), n_rows - 1, n_genes)
    if rank < 1:
        raise DataError("SVD rank is zero")
    if n_rows <= n_genes:
        gram = matrix @ matrix.T
        transform = matrix.T
    else:
        gram = matrix.T @ matrix
        transform = None
    gram = (gram + gram.T) * 0.5
    evals, evecs = np.linalg.eigh(gram)
    order = np.argsort(evals)[::-1][:rank]
    singular = np.sqrt(np.clip(evals[order], 0.0, None))
    if float(singular[0]) == 0.0:
        raise DataError("SVD leading singular value is zero")
    if transform is None:
        loadings = evecs[:, order]
    else:
        safe = np.maximum(singular, 1e-12)
        loadings = transform @ (evecs[:, order] / safe)
    for column in range(loadings.shape[1]):
        pivot = int(np.argmax(np.abs(loadings[:, column])))
        if loadings[pivot, column] < 0.0:
            loadings[:, column] *= -1.0
    return loadings


def select_lambda(profiles: Sequence[ContextMatrix], *, kind: str) -> dict[str, Any]:
    """Pick shrinkage on training contexts only. Lower MSE wins; ties shrink more."""

    assert_essential_contexts(profiles)
    if kind not in {"gene", "program"}:
        raise DataError(f"unknown shrinkage kind {kind}")
    axis = _shared_axis(profiles)
    aligned = [
        _finite_rows(align_matrix(profile, axis), profile.context_id) for profile in profiles
    ]
    prepared = []
    for index, profile in enumerate(profiles):
        sources = [aligned[other] for other in range(len(profiles)) if other != index]
        source_targets = [
            profiles[other].targets for other in range(len(profiles)) if other != index
        ]
        prepared.append(
            _prepare_source(aligned[index], profile.targets, sources, source_targets, kind)
        )
    grid = []
    best: tuple[tuple[float, float], float] | None = None
    for lam in LAMBDAS:
        per_context = [
            float(np.mean((item["prediction"][lam] - item["truth"]) ** 2)) for item in prepared
        ]
        mean_mse = float(np.mean(np.asarray(per_context, dtype=np.float64)))
        grid.append(
            {
                "lambda": lam,
                "mean_mse": mean_mse,
                "per_context_mse": per_context,
                "per_context": [profile.context_id for profile in profiles],
            }
        )
        key = (mean_mse, -lam)
        if best is None or key < best[0]:
            best = (key, lam)
    if best is None:
        raise DataError("lambda grid was empty")
    return {
        "lambda": best[1],
        "objective": "leave_one_training_context_out_mse",
        "kind": kind,
        "development_labels_used": False,
        "grid": grid,
    }


def fit_essential_baselines(
    profiles: Sequence[ContextMatrix],
    *,
    center: np.ndarray,
    loadings: np.ndarray,
    genes: tuple[str, ...],
) -> dict[str, Any]:
    """Fit B0–B3 and the W1 checkpoint model. W1 is the low-rank arm, B3."""

    assert_essential_contexts(profiles)
    template = np.asarray(center, dtype=np.float64)
    basis = np.asarray(loadings, dtype=np.float64)
    if template.shape != (len(genes),):
        raise DataError("frozen center does not match the projection gene axis")
    if basis.ndim != 2 or basis.shape != (len(genes), basis.shape[1]):
        raise DataError("frozen loadings do not match the projection gene axis")
    if basis.shape[1] < 1:
        raise DataError("frozen projection has no components")
    rows = []
    targets: list[str] = []
    for profile in profiles:
        aligned = align_matrix(profile, genes)
        rows.append(_finite_rows(aligned, profile.context_id))
        targets.extend(profile.targets)
    stacked_targets = tuple(targets)
    stacked = np.vstack(rows)
    names, gene_means = _group_mean(stacked_targets, stacked)
    coefficients = (stacked - template) @ basis
    coef_names, coef_means = _group_mean(stacked_targets, coefficients)
    if coef_names != names:
        raise DataError("gene-space and program-space target orders disagree")
    program_signatures = template + coef_means @ basis.T
    gene_lambda = select_lambda(profiles, kind="gene")
    program_lambda = select_lambda(profiles, kind="program")
    empty = np.zeros((0, len(genes)), dtype=np.float64)
    baselines = {
        "B0": FittedBaseline("B0", "zero", genes, template, 1.0, (), empty),
        "B1": FittedBaseline("B1", "global", genes, template, 1.0, (), empty),
        "B2": FittedBaseline(
            "B2",
            "gene",
            genes,
            template,
            float(gene_lambda["lambda"]),
            names,
            gene_means,
        ),
        "B3": FittedBaseline(
            "B3",
            "program",
            genes,
            template,
            float(program_lambda["lambda"]),
            names,
            program_signatures,
        ),
    }
    w1 = FittedBaseline(
        "W1",
        "program",
        genes,
        template,
        float(program_lambda["lambda"]),
        names,
        program_signatures,
    )
    baselines["W1"] = w1
    return {
        "models": baselines,
        "gene_lambda": gene_lambda,
        "program_lambda": program_lambda,
        "coefficients": coef_means,
        "coefficient_targets": names,
        "n_components": int(basis.shape[1]),
        "development_labels_used": False,
        "gwps_in_fit": False,
    }


def save_w1_checkpoint(
    path: Path,
    *,
    model: FittedBaseline,
    loadings: np.ndarray,
    coefficients: np.ndarray,
    coefficient_targets: tuple[str, ...],
    seed: int = SEED,
    fold_id: str = "dev_whole_context",
) -> dict[str, Any]:
    """Write weights only. Raw logFC arrays are not part of the checkpoint."""

    if model.name != "W1" or model.kind != "program":
        raise DataError("the C05 checkpoint is the W1 program model")
    if coefficient_targets != model.targets:
        raise DataError("checkpoint coefficients and signatures are not the same targets")
    path.parent.mkdir(parents=True, exist_ok=True)
    shrunk = (1.0 - model.lam) * np.asarray(coefficients, dtype=np.float64)
    payload = {
        "format": np.asarray(FORMAT),
        "seed": np.int64(seed),
        "fold_id": np.asarray(fold_id),
        "lambda": np.float64(model.lam),
        "genes": np.asarray(model.genes),
        "targets": np.asarray(model.targets),
        "center": np.asarray(model.template, dtype=np.float64),
        "loadings": np.asarray(loadings, dtype=np.float64),
        "coefficients": np.asarray(coefficients, dtype=np.float64),
        "shrunk_coefficients": shrunk,
        "contains_perturbation_labels": np.asarray(False),
    }
    illegal = _BANNED_CHECKPOINT_KEYS & set(payload)
    if illegal:
        raise DataError(f"checkpoint tried to store labels: {sorted(illegal)}")
    np.savez_compressed(path, **payload)
    digest = _weights_hash(
        seed=seed,
        fold_id=fold_id,
        lam=float(model.lam),
        genes=model.genes,
        targets=model.targets,
        center=payload["center"],
        loadings=payload["loadings"],
        coefficients=payload["coefficients"],
    )
    return {
        "path": path.as_posix(),
        "format": FORMAT,
        "seed": seed,
        "fold_id": fold_id,
        "lambda": float(model.lam),
        "n_genes": len(model.genes),
        "n_targets": len(model.targets),
        "n_components": int(payload["loadings"].shape[1]),
        "weights_sha256": digest,
        "contains_perturbation_labels": False,
        "unseen_target_rule": "training_center",
        "gwps_in_fit": False,
    }


def load_w1_checkpoint(path: Path) -> dict[str, Any]:
    payload = np.load(path, allow_pickle=False)
    names = set(payload.files)
    illegal = _BANNED_CHECKPOINT_KEYS & names
    if illegal:
        raise DataError(f"checkpoint contains label arrays: {sorted(illegal)}")
    if str(payload["format"]) != FORMAT:
        raise DataError(f"unexpected checkpoint format {payload['format']}")
    return {
        "format": str(payload["format"]),
        "seed": int(payload["seed"]),
        "fold_id": str(payload["fold_id"]),
        "lambda": float(payload["lambda"]),
        "genes": tuple(str(gene) for gene in payload["genes"].tolist()),
        "targets": tuple(str(target) for target in payload["targets"].tolist()),
        "center": np.asarray(payload["center"], dtype=np.float64),
        "loadings": np.asarray(payload["loadings"], dtype=np.float64),
        "coefficients": np.asarray(payload["coefficients"], dtype=np.float64),
        "shrunk_coefficients": np.asarray(payload["shrunk_coefficients"], dtype=np.float64),
        "contains_perturbation_labels": bool(payload["contains_perturbation_labels"]),
    }


def checkpoint_weights_sha256(checkpoint: Mapping[str, Any]) -> str:
    """Recompute the C05 weights digest. This does not write the checkpoint."""

    return _weights_hash(
        seed=int(checkpoint["seed"]),
        fold_id=str(checkpoint["fold_id"]),
        lam=float(checkpoint["lambda"]),
        genes=tuple(str(gene) for gene in checkpoint["genes"]),
        targets=tuple(str(target) for target in checkpoint["targets"]),
        center=np.asarray(checkpoint["center"], dtype=np.float64),
        loadings=np.asarray(checkpoint["loadings"], dtype=np.float64),
        coefficients=np.asarray(checkpoint["coefficients"], dtype=np.float64),
    )


def predict_checkpoint(checkpoint: dict[str, Any], targets: Sequence[str]) -> np.ndarray:
    """Stage-A logFC. Unseen targets get the training center. No response file is read."""

    index = {target: position for position, target in enumerate(checkpoint["targets"])}
    center = checkpoint["center"]
    loadings = checkpoint["loadings"]
    shrunk = checkpoint["shrunk_coefficients"]
    rows = []
    for target in targets:
        position = index.get(target)
        if position is None:
            rows.append(center.copy())
        else:
            rows.append(center + loadings @ shrunk[position])
    return np.vstack(rows)


def interpret_registered_gwps(
    *,
    magnitude_essential: float,
    magnitude_gwps: float,
    published_loo: float,
    corrected_loo: float | None,
    ungrouped_loo: float | None,
) -> dict[str, Any]:
    """GWPS stays an optional challenger. Direction does not promote it.

    The published source-only correlation survives only when the grouped
    K562 holdout reproduces that same number. A higher or lower corrected
    value is a different result.
    """

    magnitude_worsened = float(magnitude_gwps) < float(magnitude_essential)
    survives = (
        corrected_loo is not None
        and abs(float(corrected_loo) - float(published_loo)) <= GROUPED_LOO_TOLERANCE
    )
    reasons = []
    if magnitude_worsened:
        reasons.append(
            "template-removed magnitude correlation worsened "
            f"({magnitude_essential:.6f} to {magnitude_gwps:.6f})"
        )
    reasons.append("a residual or sign gain is not a promotion rule")
    if not survives:
        reasons.append(
            "the published source-only correlation does not survive grouping "
            "K562 essential with K562 genome-wide"
        )
    reasons.append("a second W1 fit is deferred so the October 18 checkpoint stays the baseline")
    return {
        "role": "optional_registered_challenger",
        "promoted": False,
        "replaces_baseline": False,
        "w1_refit": False,
        "magnitude_worsened": magnitude_worsened,
        "published_loo_survives_grouped_k562": survives,
        "published_loo": float(published_loo),
        "ungrouped_loo": ungrouped_loo,
        "corrected_loo": corrected_loo,
        "tolerance": GROUPED_LOO_TOLERANCE,
        "reasons": reasons,
    }


def _shared_axis(profiles: Sequence[ContextMatrix]) -> tuple[str, ...]:
    sets = [set(profile.genes) for profile in profiles]
    axis = tuple(sorted(set.intersection(*sets)))
    if len(axis) < 2:
        raise DataError("training contexts share fewer than two genes")
    return axis


def _finite_rows(aligned: np.ndarray, context_id: str) -> np.ndarray:
    if not np.isfinite(aligned).all():
        raise DataError(
            f"{context_id} has a missing gene on the training axis; it was not filled with zero"
        )
    return aligned


def _group_mean(
    targets: tuple[str, ...] | list[str],
    rows: np.ndarray,
) -> tuple[tuple[str, ...], np.ndarray]:
    buckets: dict[str, list[np.ndarray]] = {}
    for target, row in zip(targets, rows, strict=True):
        buckets.setdefault(target, []).append(np.asarray(row, dtype=np.float64))
    names = tuple(sorted(buckets))
    means = np.vstack([np.mean(np.vstack(buckets[name]), axis=0) for name in names])
    return names, means


def _prepare_source(
    truth: np.ndarray,
    truth_targets: tuple[str, ...],
    sources: list[np.ndarray],
    source_targets: list[tuple[str, ...]],
    kind: str,
) -> dict[str, Any]:
    """Fit one held-in context, then store a prediction per shrinkage value."""

    stacked = np.vstack(sources)
    labels: list[str] = []
    for group in source_targets:
        labels.extend(group)
    template = stacked.mean(axis=0)
    if kind == "gene":
        names, signatures = _group_mean(tuple(labels), stacked)
    else:
        loadings = fit_loadings(stacked - template, N_COMPONENTS)
        coefficients = (stacked - template) @ loadings
        names, mean_coef = _group_mean(tuple(labels), coefficients)
        signatures = template + mean_coef @ loadings.T
    index = {target: position for position, target in enumerate(names)}
    prediction = {}
    for lam in LAMBDAS:
        rows = []
        for target in truth_targets:
            position = index.get(target)
            if position is None:
                rows.append(template)
            else:
                rows.append((1.0 - lam) * signatures[position] + lam * template)
        prediction[lam] = np.vstack(rows)
    if truth.shape[0] == 0:
        raise DataError("leave-one-context-out context has no targets")
    return {"truth": truth, "prediction": prediction}


def _weights_hash(
    *,
    seed: int,
    fold_id: str,
    lam: float,
    genes: tuple[str, ...],
    targets: tuple[str, ...],
    center: np.ndarray,
    loadings: np.ndarray,
    coefficients: np.ndarray,
) -> str:
    parts = [
        FORMAT.encode(),
        np.int64(seed).tobytes(),
        fold_id.encode(),
        np.float64(lam).tobytes(),
        "\n".join(genes).encode(),
        "\n".join(targets).encode(),
        np.ascontiguousarray(center, dtype=np.float64).tobytes(),
        np.ascontiguousarray(loadings, dtype=np.float64).tobytes(),
        np.ascontiguousarray(coefficients, dtype=np.float64).tobytes(),
    ]
    return bytes_hash(b"".join(parts))
