from __future__ import annotations

import json
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from vcc26.data.hashing import file_hash
from vcc26.errors import ContractError
from vcc26.inference.ntc_calibrate import calibrate_context
from vcc26.inference.ntc_decoder import (
    MAX_TARGET_CELLS,
    align_logfc,
    assert_chunk_bounds,
    compare_rates,
    rate_plan,
    sample_target_counts,
)
from vcc26.io.step_c06 import FROZEN_WEIGHTS_SHA256, write_c06
from vcc26.model.w1 import (
    FittedBaseline,
    checkpoint_weights_sha256,
    load_w1_checkpoint,
    save_w1_checkpoint,
)

_FORBIDDEN_DENSITY = (".toarray(", ".todense(")
_DECODER_SOURCES = (
    "src/vcc26/inference/ntc_decoder.py",
    "src/vcc26/inference/ntc_calibrate.py",
    "src/vcc26/io/h5ad_stream.py",
    "src/vcc26/io/step_c06.py",
)


def test_off_axis_genes_stay_missing_and_keep_control_mass() -> None:
    genes = ("G1", "G0", "G2")
    aligned = align_logfc(genes, ("G1", "G0"), np.array([0.0, 1.0]))
    assert aligned["n_on_axis"] == 2
    assert aligned["n_off_axis"] == 1
    assert np.isnan(aligned["logfc"][2])
    plan = rate_plan(
        np.array([10.0, 0.0, 5.0]),
        aligned["logfc"],
        aligned["on_axis"],
    )
    # G0 has no control counts, so a finite logFC cannot create them.
    assert plan["p_ntc"][1] == 0.0
    assert plan["p_w1"][1] == 0.0
    # G2 is off-axis: factor 1 before renormalization.
    offset = plan["log2_renorm_offset"]
    assert offset == pytest.approx(np.log2(plan["mass_ratio"]))
    assert np.log2(plan["p_w1"][2] / plan["p_ntc"][2]) == pytest.approx(-offset)
    filled = aligned["logfc"].copy()
    filled[2] = 0.0
    with pytest.raises(ContractError, match="off-axis"):
        rate_plan(np.array([10.0, 0.0, 5.0]), filled, aligned["on_axis"])


def test_zero_effect_is_not_implausible_and_a_heavy_shift_is() -> None:
    base = np.array([50.0, 30.0, 20.0])
    logfc = np.array([0.0, np.nan, -0.1])
    on_axis = np.array([True, False, True])
    calm = compare_rates(rate_plan(base, logfc, on_axis))
    assert calm["center_shift_implausible"] is False
    assert calm["total_variation"] < 0.25
    assert calm["copies_ntc_rows"] is False
    extreme = np.array([8.0, np.nan, 0.0])
    shifted = compare_rates(rate_plan(base, extreme, on_axis))
    assert shifted["center_shift_implausible"] is True
    assert shifted["total_variation"] > 0.25
    assert shifted["official_score_claimed"] is False


def test_sampler_is_reproducible_bounded_and_uses_control_depths() -> None:
    probabilities = np.array([0.5, 0.3, 0.2])
    depths = np.array([8, 11, 9], dtype=np.int64)
    first = sample_target_counts(probabilities, depths, 65, 7)
    second = sample_target_counts(probabilities, depths, 65, 7)
    third = sample_target_counts(probabilities, depths, 65, 8)
    assert first.shape == (65, 3)
    assert np.array_equal(first.toarray(), second.toarray())
    assert not np.array_equal(first.toarray(), third.toarray())
    assert first.dtype == np.int32
    assert first.nnz == np.count_nonzero(first.data)
    assert np.all(first.data > 0)
    realized = np.asarray(first.sum(axis=1)).ravel()
    assert set(realized.tolist()).issubset({8, 11, 9})
    with pytest.raises(ContractError, match="full prediction"):
        sample_target_counts(probabilities, depths, MAX_TARGET_CELLS + 1, 0)
    with pytest.raises(ContractError, match="bounded"):
        assert_chunk_bounds(360_000, 18_533)
    assert_chunk_bounds(64, 18_533)


def test_streaming_calibration_matches_sparse_totals(tmp_path: Path) -> None:
    genes = ("G1", "G0", "G2")
    counts = sparse.csr_matrix(
        np.array(
            [
                [4, 0, 1],
                [0, 2, 2],
                [3, 1, 0],
                [5, 0, 0],
            ],
            dtype=np.int32,
        )
    )
    _write_controls(tmp_path, "B", genes, counts, guides=("g1", "g1", "g2", "g2"))
    calibration = calibrate_context(
        tmp_path / "context_B.h5ad",
        context="B",
        genes=genes,
    )
    assert calibration.n_cells == 4
    assert np.allclose(calibration.gene_sum, np.array([12.0, 3.0, 3.0]))
    assert calibration.gene_nnz.tolist() == [3, 2, 2]
    assert calibration.library_sizes.tolist() == [5, 4, 4, 5]
    assert calibration.counts_are_integers is True
    assert calibration.guide_field == "ntc_id"
    assert calibration.n_guides == 2
    assert calibration.guide_median_depth_cv is not None


def test_fixture_decoder_preserves_labels_genes_and_checkpoint(
    tmp_path: Path,
    repo_root: Path,
) -> None:
    bundle = _fixture_bundle(tmp_path / "bundle")
    checkpoint = tmp_path / "w1_fixture.npz"
    _save_fixture_checkpoint(checkpoint, ("G1", "G0"), np.array([0.0, -0.2]), ("T_B", "T_A"))
    before = checkpoint.read_bytes()
    out = tmp_path / "out"
    report_path = tmp_path / "C06.json"
    document = write_c06(
        report_path,
        repo=repo_root,
        checkpoint_path=checkpoint,
        bundle=bundle,
        processed_dir=tmp_path / "processed",
        out_dir=out,
        command="fixture-c06",
        allow_fixture=True,
        cells_per_target=4,
        diagnostic_cells=8,
        permissions_path=repo_root / "configs/compliance/permissions.yaml",
        run_vcc_prep=False,
    )
    assert document["status"] == "pass"
    assert document["official_scores_claimed"] is False
    assert document["ready_for_c07"] is False
    assert document["ready_for_c08"] is False
    assert document["w1_refit"] is False
    assert document["challengers_promoted"] == {
        "gwps": False,
        "depmap": False,
        "pie": False,
        "w2r": False,
        "h_mz": False,
    }
    assert document["stage_a"]["shared_profile"] is True
    assert document["stage_a"]["center"]["n_off_official_axis"] == 1
    assert document["count_distribution_blocker"] is None
    assert document["comparator"][0]["analytical"]["center_shift_implausible"] is False
    assert document["comparator"][0]["copies_ntc_rows"] is False
    assert document["bundle"]["context_label_source"] == "phase_manifest"
    assert document["bundle"]["contexts"] == ["B", "A"]
    prediction = document["prediction"]["validation"]
    assert prediction["n_obs"] == 16
    assert prediction["n_vars"] == 3
    assert prediction["context_order"] == ["B", "A"]
    assert prediction["densified"] is False
    assert checkpoint.read_bytes() == before
    adata = ad.read_h5ad(out / "validation_model.h5ad", backed="r")
    try:
        assert tuple(adata.var_names) == ("G1", "G0", "G2")
        assert tuple(adata.obs.columns) == ("context", "target_gene")
        labels = list(
            zip(adata.obs["context"].astype(str), adata.obs["target_gene"].astype(str), strict=True)
        )
    finally:
        adata.file.close()
    assert labels[:4] == [("B", "T_B")] * 4
    assert labels[4:8] == [("B", "T_A")] * 4
    assert labels[8:12] == [("A", "T_B")] * 4
    assert "non-targeting" not in {target for _context, target in labels}
    again = write_c06(
        report_path,
        repo=repo_root,
        checkpoint_path=checkpoint,
        bundle=bundle,
        processed_dir=tmp_path / "processed",
        out_dir=out,
        command="fixture-c06",
        allow_fixture=True,
        cells_per_target=4,
        diagnostic_cells=8,
        permissions_path=repo_root / "configs/compliance/permissions.yaml",
        run_vcc_prep=False,
    )
    assert again["prediction"]["shards_reused"] == 4
    assert again["prediction"]["shards_written"] == 0
    assert again["prediction"]["h5ad_sha256"] == document["prediction"]["h5ad_sha256"]


def test_extreme_center_is_reported_and_still_writes_counts(
    tmp_path: Path,
    repo_root: Path,
) -> None:
    bundle = _fixture_bundle(tmp_path / "bundle")
    checkpoint = tmp_path / "w1_extreme.npz"
    _save_fixture_checkpoint(checkpoint, ("G1", "G0"), np.array([8.0, 0.0]), ("T_B", "T_A"))
    document = write_c06(
        tmp_path / "C06.json",
        repo=repo_root,
        checkpoint_path=checkpoint,
        bundle=bundle,
        processed_dir=tmp_path / "processed",
        out_dir=tmp_path / "out",
        command="fixture-extreme",
        allow_fixture=True,
        cells_per_target=4,
        diagnostic_cells=4,
        permissions_path=repo_root / "configs/compliance/permissions.yaml",
        run_vcc_prep=False,
    )
    blocker = document["count_distribution_blocker"]
    assert blocker["measured"] is True
    assert blocker["implausible"] is True
    assert blocker["blocks_file"] is False
    assert document["status"] == "pass"
    assert document["official_scores_claimed"] is False
    assert (tmp_path / "out" / "validation_model.h5ad").is_file()
    assert document["ready_for_c07"] is False


def test_missing_controls_block_packaging_without_inventing_counts(
    tmp_path: Path,
    repo_root: Path,
) -> None:
    bundle = tmp_path / "bundle"
    bundle.mkdir()
    _write_table(bundle / "gene_names.csv", "gene_name", ["G1", "G0"])
    _write_table(bundle / "pert_counts.csv", "target_gene", ["T_B", "T_A"])
    (bundle / "manifest.json").write_text(
        json.dumps({"contexts": ["B", "A"], "cells_per_pert": 4, "control_label": "non-targeting"}),
        encoding="utf-8",
    )
    checkpoint = tmp_path / "w1_fixture.npz"
    _save_fixture_checkpoint(checkpoint, ("G1", "G0"), np.array([0.0, 0.0]), ("T_B", "T_A"))
    out = tmp_path / "out"
    document = write_c06(
        tmp_path / "C06.json",
        repo=repo_root,
        checkpoint_path=checkpoint,
        bundle=bundle,
        processed_dir=tmp_path / "processed",
        out_dir=out,
        command="fixture-missing",
        allow_fixture=True,
        cells_per_target=4,
        permissions_path=repo_root / "configs/compliance/permissions.yaml",
    )
    assert document["status"] == "blocked"
    assert document["ready_for_c07"] is False
    assert document["count_distribution_blocker"]["measured"] is False
    assert document["count_distribution_blocker"]["implausible"] is None
    assert "context_B.h5ad" in document["packaging_blocker"]
    assert not (out / "validation_model.h5ad").exists()
    assert not (out / "validation_model.vcc").exists()
    assert all(metric is None for metric in document["official_six_metric_10x_flex"].values())


def test_frozen_c05_checkpoint_hash_is_unchanged(repo_root: Path) -> None:
    path = repo_root / "checkpoints/c05/w1_dev_whole_context.npz"
    if not path.is_file():
        pytest.skip("frozen checkpoint is not on this machine")
    before = file_hash(path)
    loaded = load_w1_checkpoint(path)
    assert checkpoint_weights_sha256(loaded) == FROZEN_WEIGHTS_SHA256
    assert loaded["lambda"] == 1.0
    assert file_hash(path) == before


def test_decoder_sources_do_not_densify_or_promote_challengers(repo_root: Path) -> None:
    for relative in _DECODER_SOURCES:
        text = (repo_root / relative).read_text(encoding="utf-8")
        for token in _FORBIDDEN_DENSITY:
            assert token not in text
        assert "gwps_profiles" not in text
        assert "pie_readiness" not in text
        assert "vcc submit" not in text


def test_vcc_prep_accepts_the_streamed_h5ad(tmp_path: Path, repo_root: Path) -> None:
    bundle = _fixture_bundle(tmp_path / "bundle")
    checkpoint = tmp_path / "w1_fixture.npz"
    _save_fixture_checkpoint(checkpoint, ("G1", "G0"), np.array([0.0, -0.2]), ("T_B", "T_A"))
    out = tmp_path / "out"
    write_c06(
        tmp_path / "C06.json",
        repo=repo_root,
        checkpoint_path=checkpoint,
        bundle=bundle,
        processed_dir=tmp_path / "processed",
        out_dir=out,
        command="fixture-prep",
        allow_fixture=True,
        cells_per_target=4,
        diagnostic_cells=4,
        permissions_path=repo_root / "configs/compliance/permissions.yaml",
        run_vcc_prep=False,
    )
    proc = subprocess.run(
        [
            "vcc",
            "prep",
            str(out / "validation_model.h5ad"),
            "-g",
            str(bundle / "gene_names.csv"),
            "--perts",
            str(bundle / "pert_counts.csv"),
            "--contexts",
            "B,A",
            "--expected-gene-dim",
            "3",
            "--cells-per-pert",
            "4",
            "-o",
            str(tmp_path / "fixture.vcc"),
            "--dry-run",
            "--json",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr[-2000:] + proc.stdout[-2000:]


def _fixture_bundle(bundle: Path) -> Path:
    bundle.mkdir(parents=True)
    genes = ("G1", "G0", "G2")
    _write_table(bundle / "gene_names.csv", "gene_name", list(genes))
    _write_table(bundle / "pert_counts.csv", "target_gene", ["T_B", "T_A"])
    (bundle / "manifest.json").write_text(
        json.dumps(
            {
                "contexts": ["B", "A"],
                "cells_per_pert": 4,
                "control_label": "non-targeting",
            }
        ),
        encoding="utf-8",
    )
    draws = np.array(
        [
            [6, 0, 2],
            [5, 1, 2],
            [4, 0, 3],
            [7, 1, 1],
            [5, 0, 2],
            [6, 1, 2],
        ],
        dtype=np.int32,
    )
    guides = ("ga", "ga", "gb", "gb", "ga", "gb")
    for context in ("B", "A"):
        _write_controls(bundle, context, genes, sparse.csr_matrix(draws), guides=guides)
    return bundle


def _write_controls(
    bundle: Path,
    context: str,
    genes: tuple[str, ...],
    counts: sparse.csr_matrix,
    *,
    guides: tuple[str, ...],
) -> None:
    obs = pd.DataFrame(
        {
            "context": [context] * counts.shape[0],
            "target_gene": ["non-targeting"] * counts.shape[0],
            "ntc_id": list(guides),
        }
    )
    var = pd.DataFrame(index=pd.Index(list(genes), dtype=str, name="gene_symbol"))
    path = bundle / f"context_{context}.h5ad"
    ad.AnnData(X=counts.astype(np.int32), obs=obs, var=var).write_h5ad(path)


def _save_fixture_checkpoint(
    path: Path,
    genes: tuple[str, ...],
    center: np.ndarray,
    targets: tuple[str, ...],
) -> None:
    loadings = np.zeros((len(genes), 2), dtype=np.float64)
    loadings[0, 0] = 1.0
    loadings[-1, 1] = 1.0
    coefficients = np.zeros((len(targets), 2), dtype=np.float64)
    signatures = np.vstack([np.asarray(center, dtype=np.float64) for _target in targets])
    model = FittedBaseline(
        "W1",
        "program",
        genes,
        np.asarray(center, dtype=np.float64),
        1.0,
        targets,
        signatures,
    )
    save_w1_checkpoint(
        path,
        model=model,
        loadings=loadings,
        coefficients=coefficients,
        coefficient_targets=targets,
        seed=0,
        fold_id="fixture",
    )


def _write_table(path: Path, header: str, rows: list[str]) -> None:
    path.write_text(header + "\n" + "\n".join(rows) + "\n", encoding="utf-8")

