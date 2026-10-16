from __future__ import annotations

import inspect
from pathlib import Path

import numpy as np
import pytest

from vcc26.data.retrieval_compare import ProfileSet, source_only_loo
from vcc26.errors import DataError
from vcc26.io.step_c05 import _assert_checkpoint_dir, frozen_byte_hash
from vcc26.model.diagnostics import evaluate_models
from vcc26.model.w1 import (
    SEED,
    ContextMatrix,
    fit_essential_baselines,
    fit_loadings,
    interpret_registered_gwps,
    load_w1_checkpoint,
    save_w1_checkpoint,
    select_lambda,
)


def _genes() -> tuple[str, ...]:
    return tuple(f"G{index:02d}" for index in range(60))


def _profiles(scale: float) -> list[ContextMatrix]:
    genes = _genes()
    signal = np.linspace(-1.0, 1.0, 60)
    signal = signal - signal.mean()
    matrix = np.vstack([signal, -signal])
    return [
        ContextMatrix("replogle_k562_essential", genes, ("T", "U"), matrix),
        ContextMatrix("replogle_rpe1_essential", genes, ("T", "U"), matrix * scale),
    ]


def _basis(profiles: list[ContextMatrix]) -> tuple[np.ndarray, np.ndarray]:
    stacked = np.vstack([profile.matrix for profile in profiles])
    center = stacked.mean(axis=0)
    loadings = fit_loadings(stacked - center, 16)
    return center, loadings


def test_fit_refuses_jiang_and_gwps() -> None:
    genes = _genes()
    signal = np.linspace(-1.0, 1.0, 60)
    good = _profiles(1.0)[0]
    with pytest.raises(DataError, match="refuses"):
        fit_essential_baselines(
            [good, ContextMatrix("jiang_a549", genes, ("T", "U"), np.vstack([signal, -signal]))],
            center=signal,
            loadings=np.ones((60, 2)),
            genes=genes,
        )
    with pytest.raises(DataError, match="refuses"):
        select_lambda(
            [
                good,
                ContextMatrix(
                    "replogle_k562_gwps",
                    genes,
                    ("T", "U"),
                    np.vstack([signal, -signal]),
                ),
            ],
            kind="gene",
        )


def test_lambda_transfers_when_contexts_agree_and_shrinks_when_they_do_not() -> None:
    agreed = select_lambda(_profiles(1.0), kind="program")
    opposed = select_lambda(_profiles(-1.0), kind="gene")
    assert agreed["lambda"] == 0.0
    assert agreed["development_labels_used"] is False
    assert opposed["lambda"] == 1.0
    assert "a549" not in inspect.signature(select_lambda).parameters


def test_unseen_target_uses_the_training_center_and_missing_genes_stay_missing() -> None:
    profiles = _profiles(1.0)
    center, loadings = _basis(profiles)
    fit = fit_essential_baselines(profiles, center=center, loadings=loadings, genes=_genes())
    model = fit["models"]["W1"]
    assert fit["gwps_in_fit"] is False
    assert np.allclose(model.predict("ABSENT"), model.template)
    assert model.kind == "program"
    assert np.allclose(fit["models"]["B0"].predict("T"), 0.0)
    assert np.allclose(fit["models"]["B1"].predict("T"), model.template)
    truth_genes = _genes() + ("EXTRA",)
    truth = ContextMatrix(
        "jiang_a549",
        truth_genes,
        ("T", "ABSENT"),
        np.vstack([np.concatenate([profiles[0].matrix[0], [np.nan]]), np.ones(61)]),
    )
    scored = evaluate_models(
        fit["models"],
        truth,
        train_targets=set(model.targets),
        template_genes=model.genes,
        template=model.template,
        min_genes=50,
        n_bootstrap=20,
        seed=SEED,
    )
    rows = {(row["model"], row["target"]): row for row in scored["per_target"]}
    assert rows[("W1", "ABSENT")]["stratum"] == "unseen"
    assert rows[("W1", "ABSENT")]["residual_pearson"] is None
    assert rows[("W1", "T")]["stratum"] == "seen"
    assert scored["official_six_metric_10x_flex"]["score"]["PDS"] is None
    assert scored["official_metric"] is False
    repeated = evaluate_models(
        fit["models"],
        truth,
        train_targets=set(model.targets),
        template_genes=model.genes,
        template=model.template,
        min_genes=50,
        n_bootstrap=20,
        seed=SEED,
    )
    assert repeated["summaries"] == scored["summaries"]


def test_checkpoint_has_weights_only_and_reloads(tmp_path: Path) -> None:
    profiles = _profiles(0.5)
    center, loadings = _basis(profiles)
    fit = fit_essential_baselines(profiles, center=center, loadings=loadings, genes=_genes())
    path = tmp_path / "w1.npz"
    first = save_w1_checkpoint(
        path,
        model=fit["models"]["W1"],
        loadings=loadings,
        coefficients=fit["coefficients"],
        coefficient_targets=fit["coefficient_targets"],
    )
    second = save_w1_checkpoint(
        tmp_path / "w1_again.npz",
        model=fit["models"]["W1"],
        loadings=loadings,
        coefficients=fit["coefficients"],
        coefficient_targets=fit["coefficient_targets"],
    )
    assert first["weights_sha256"] == second["weights_sha256"]
    loaded = np.load(path, allow_pickle=False)
    assert "logfc" not in loaded.files
    assert "perturbation_labels" not in loaded.files
    restored = load_w1_checkpoint(path)
    assert restored["contains_perturbation_labels"] is False
    assert restored["seed"] == 0


def test_grouped_k562_holdout_drops_gwps() -> None:
    genes = _genes()
    base = np.linspace(-1.0, 1.0, 60)
    base = base - base.mean()
    other = np.ones(60)
    other[::2] *= -1.0
    other = other - other.mean()
    other = other - base * np.dot(other, base) / np.dot(base, base)
    k562 = ProfileSet("replogle_k562_essential", genes, ("T", "U"), np.vstack([base, -base]))
    rpe = ProfileSet("replogle_rpe1_essential", genes, ("T", "U"), np.vstack([other, -other]))
    gwps = ProfileSet("replogle_k562_gwps", genes, ("T", "U"), np.vstack([base, -base]))
    donors = [k562, rpe]
    ungrouped = source_only_loo(donors, gwps=gwps, alpha=1.0, lam=0.0, group_same_cell_line=False)
    grouped = source_only_loo(donors, gwps=gwps, alpha=1.0, lam=0.0, group_same_cell_line=True)
    by_ungrouped = {row["held_out"]: row for row in ungrouped["per_holdout"]}
    by_grouped = {row["held_out"]: row for row in grouped["per_holdout"]}
    assert by_ungrouped["replogle_k562_essential"]["gwps_used"] is True
    assert by_grouped["replogle_k562_essential"]["gwps_used"] is False
    assert by_grouped["replogle_k562_essential"]["donors_used"] == ["replogle_rpe1_essential"]
    assert by_ungrouped["replogle_k562_essential"]["mean_residual_pearson"] == pytest.approx(1.0)
    grouped_k562 = by_grouped["replogle_k562_essential"]["mean_residual_pearson"]
    assert grouped_k562 == pytest.approx(0.0, abs=1e-8)
    assert grouped["mean_residual_pearson"] < ungrouped["mean_residual_pearson"] - 0.4
    assert ungrouped["development_labels_used"] is False


def test_published_loo_does_not_survive_a_real_change_and_gwps_is_not_promoted() -> None:
    decision = interpret_registered_gwps(
        magnitude_essential=0.1891730992887595,
        magnitude_gwps=0.16427280342829337,
        published_loo=0.3271922487831308,
        corrected_loo=0.10,
        ungrouped_loo=0.3271922487831308,
    )
    assert decision["magnitude_worsened"] is True
    assert decision["published_loo_survives_grouped_k562"] is False
    assert decision["promoted"] is False
    assert decision["w1_refit"] is False
    same = interpret_registered_gwps(
        magnitude_essential=0.2,
        magnitude_gwps=0.1,
        published_loo=0.327,
        corrected_loo=0.327,
        ungrouped_loo=0.327,
    )
    assert same["published_loo_survives_grouped_k562"] is True
    assert same["promoted"] is False


def test_byte_hash_does_not_parse_and_checkpoints_stay_on_workspace(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    path = tmp_path / "jiang_bxpc3.logfc.npz"
    path.write_bytes(b"not-a-real-npz")

    def boom(*_args: object, **_kwargs: object) -> None:
        raise AssertionError("parsed")

    monkeypatch.setattr(np, "load", boom)
    assert len(frozen_byte_hash(path)) == 64
    with pytest.raises(DataError, match="processed"):
        _assert_checkpoint_dir(Path("/workspace/data/processed/c05"))
    with pytest.raises(DataError, match="/workspace"):
        _assert_checkpoint_dir(Path("/tmp/c05-not-workspace"))
