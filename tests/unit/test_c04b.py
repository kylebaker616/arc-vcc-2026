from __future__ import annotations

import inspect
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from vcc26.data.gwps import (
    assert_not_sealed,
    classify_perturbations,
    collection_days_from_description,
    decide_c04b,
    read_official_symbols,
    seen_unseen,
    symbol_from_label,
)
from vcc26.data.gwps_profiles import gwps_profiles_for_targets, profile_set_from_npz
from vcc26.data.retrieval_compare import ProfileSet, fit_shrinkage
from vcc26.errors import DataError


def test_construct_index_is_not_an_ensembl_var_name() -> None:
    assert symbol_from_label("0_A1BG_P1_ENSG00000121410") == "A1BG"
    assert symbol_from_label("10000_ZBTB46_P1P2_ENSG00000130584") == "ZBTB46"
    assert symbol_from_label("10748_non-targeting_non-targeting_non-targeting") == "non-targeting"
    assert symbol_from_label("10269_ZNF286B_P1P2_nan") == "ZNF286B"
    assert symbol_from_label("3044_FCGR2C_ENST00000543859.1_nan") == "FCGR2C"
    assert symbol_from_label("ABCD1") == "ABCD1"


def test_official_symbol_header_is_not_a_gene(tmp_path: Path) -> None:
    path = tmp_path / "gene_names.csv"
    path.write_text("gene_name\nBRCA1\nTP53\n", encoding="utf-8")
    assert read_official_symbols(path) == ["BRCA1", "TP53"]


def test_expressed_panel_gene_is_not_counted_as_targeted() -> None:
    result = classify_perturbations(
        ["A", "A", "B", "non-targeting"],
        num_cells=np.array([10.0, 80.0, 80.0, 100.0]),
        pct_expr=np.array([-0.2, -0.9, -0.1, np.nan]),
        energy_p=np.array([0.4, 0.01, 0.01, 1.0]),
        is_control=np.array([False, False, False, True]),
        panel=["A", "B", "C"],
        expression_axis=["A", "C"],
    )
    assert result["panel_expression_axis_overlap"] == ["A", "C"]
    assert result["panel_raw_targeted"] == ["A", "B"]
    assert result["panel_absent"] == ["C"]
    assert result["panel_expressed_not_targeted"] == ["C"]
    assert result["panel_qc_valid"] == ["A", "B"]
    assert result["panel_strong_response"] == ["A"]
    assert result["panel_weak"] == []
    assert result["n_raw_targets"] == 2


def test_seen_unseen_reassignment_does_not_keep_the_old_split() -> None:
    essential = {"SHARED", "ESSENTIAL_ONLY"}
    gwps = {"SHARED", "NEW"}
    development = {"SHARED", "NEW", "UNSEEN"}
    result = seen_unseen(essential, gwps, development)
    assert result["original_seen"] == 1
    assert result["original_unseen"] == 2
    assert result["augmented_seen"] == 2
    assert result["augmented_unseen"] == 1
    assert result["gained_seen_targets"] == ["NEW"]
    assert result["sealed_contexts_opened"] is False


def test_sealed_artifacts_are_refused(tmp_path: Path) -> None:
    path = tmp_path / "jiang_bxpc3.obs.parquet"
    path.write_text("sealed", encoding="utf-8")
    with pytest.raises(DataError, match="sealed"):
        assert_not_sealed(path)
    with pytest.raises(DataError, match="sealed"):
        profile_set_from_npz(tmp_path / "sealed_fold.json", "jiang_bxpc3")


def test_collection_days_come_from_the_article_text() -> None:
    text = (
        "<li>K562 genome-scale perturb-seq sampled at day 8 post-transduction (K562_gwps)</li>"
        "<li>K562 essential-scale perturb-seq sampled at day 6 "
        "post-transduction (K562_essential)</li>"
        "<li>RPE1 essential-scale perturb-seq sampled at day 7 post-transduction (rpe1)</li>"
    )
    days = collection_days_from_description(text)
    assert days["k562_gwps_day"] == 8
    assert days["k562_essential_day"] == 6
    assert days["rpe1_essential_day"] == 7
    assert days["stored_in_h5ad"] is False
    assert collection_days_from_description("no schedule")["k562_gwps_day"] is None


def test_shrinkage_fit_ignores_development_only_donor_rows() -> None:
    signature = inspect.signature(fit_shrinkage)
    assert "truth" not in signature.parameters
    assert "a549" not in signature.parameters
    genes = tuple(f"G{index:02d}" for index in range(60))
    signal = np.linspace(-1.0, 1.0, 60)
    k562 = ProfileSet(
        "replogle_k562_essential",
        genes,
        ("T", "U"),
        np.vstack([signal, -signal]),
    )
    rpe = ProfileSet(
        "replogle_rpe1_essential",
        genes,
        ("T", "U"),
        np.vstack([signal * 0.9, -signal * 0.9]),
    )
    extra = np.vstack([signal, -signal, np.zeros(60)])
    gwps = ProfileSet("replogle_k562_gwps", genes, ("T", "U", "ONLY"), extra)
    holdouts = ("replogle_k562_essential", "replogle_rpe1_essential")
    first = fit_shrinkage([k562, rpe], gwps=gwps, holdout_context_ids=holdouts)
    mutated = extra.copy()
    mutated[2] = np.linspace(1.0, -1.0, 60)
    gwps_mutated = ProfileSet("replogle_k562_gwps", genes, ("T", "U", "ONLY"), mutated)
    second = fit_shrinkage([k562, rpe], gwps=gwps_mutated, holdout_context_ids=holdouts)
    assert first["alpha"] == second["alpha"]
    assert first["lambda"] == second["lambda"]
    with pytest.raises(DataError, match="Jiang"):
        fit_shrinkage(
            [ProfileSet("jiang_a549", genes, ("T",), signal.reshape(1, -1))],
            gwps=None,
            holdout_context_ids=("jiang_a549",),
        )


def test_decision_requires_paired_improvement() -> None:
    blocked = decide_c04b(
        checksum_ok=False,
        labels_ok=True,
        raw_panel_overlap=10,
        essential_targeted_overlap=0,
        paired_targets=40,
        mean_paired_delta=0.1,
        fraction_targets_improved=0.8,
    )
    assert blocked["decision"] == "BLOCKED"
    queued = decide_c04b(
        checksum_ok=True,
        labels_ok=True,
        raw_panel_overlap=10,
        essential_targeted_overlap=0,
        paired_targets=None,
        mean_paired_delta=None,
        fraction_targets_improved=None,
    )
    assert queued["decision"] == "DEFER"
    assert queued["challenger"] == "QUEUED"
    weak = decide_c04b(
        checksum_ok=True,
        labels_ok=True,
        raw_panel_overlap=10,
        essential_targeted_overlap=0,
        paired_targets=40,
        mean_paired_delta=-0.01,
        fraction_targets_improved=0.2,
    )
    assert weak["decision"] == "DEFER"
    ready = decide_c04b(
        checksum_ok=True,
        labels_ok=True,
        raw_panel_overlap=10,
        essential_targeted_overlap=0,
        paired_targets=40,
        mean_paired_delta=0.05,
        fraction_targets_improved=0.6,
    )
    assert ready["decision"] == "GO"
    assert "unchanged" in ready["reason"]


def test_selected_gwps_rows_do_not_keep_the_full_matrix(tmp_path: Path) -> None:
    path = tmp_path / "K562_gwps_raw_bulk_01.h5ad"
    counts = np.array(
        [
            [10.0, 10.0, 10.0],
            [1.0, 10.0, 10.0],
            [1.0, 10.0, 10.0],
            [0.0, 0.0, 0.0],
        ],
        dtype=np.float32,
    )
    obs = pd.DataFrame(
        {"core_control": [True, False, False, False]},
        index=[
            "1_non-targeting_non-targeting_non-targeting",
            "2_GENE1_P1_ENSG00000000001",
            "3_GENE1_P2_ENSG00000000001",
            "4_GENE1_P3_ENSG00000000001",
        ],
    )
    obs.index.name = "gene_transcript"
    var = pd.DataFrame(
        {"gene_name": ["GENE1", "GENE2", "GENE3"]},
        index=["ENSG00000000001", "ENSG00000000002", "ENSG00000000003"],
    )
    ad.AnnData(counts, obs=obs, var=var).write_h5ad(path)
    profile, meta = gwps_profiles_for_targets(path, {"GENE1"})
    assert meta["full_matrix_retained"] is False
    assert meta["perturbation_rows_skipped_nonpositive"] == 1
    assert profile.targets == ("GENE1",)
    assert profile.matrix.shape == (1, 3)
    assert profile.matrix[0, 0] < 0
    assert profile.matrix[0, 0] < profile.matrix[0, 1]
