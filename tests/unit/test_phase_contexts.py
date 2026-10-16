from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

from vcc26.errors import ContractError
from vcc26.io.challenge_contract import (
    CELLS_PER_TARGET,
    MAX_COUNTS_PER_CELL,
    MAX_STORED_SPARSE_ENTRIES,
    N_CONTEXTS,
    N_GENES,
    N_PREDICTED_CELLS,
    N_TARGETS,
    assert_gene_axis,
    assert_gene_order,
    assert_official_phase,
    assert_prediction_matrix,
    context_labels,
    prediction_task_order,
)


def test_context_labels_follow_manifest_order_not_alphabetical() -> None:
    manifest = {
        "contexts": ["C", "A", "B"],
        "n_genes": N_GENES,
        "n_constructs": N_TARGETS,
        "cells_per_pert": CELLS_PER_TARGET,
    }
    assert context_labels(manifest) == ("C", "A", "B")
    assert context_labels(manifest) != tuple(sorted(manifest["contexts"]))
    assert assert_official_phase(manifest) == ("C", "A", "B")
    final_manifest = {"contexts": ["F", "D", "E"]}
    assert context_labels(final_manifest) == ("F", "D", "E")


def test_missing_manifest_contexts_fail_closed() -> None:
    with pytest.raises(ContractError, match="phase manifest"):
        context_labels({})
    with pytest.raises(ContractError):
        context_labels({"contexts": ["A", "A"]})


def test_context_loader_does_not_sort() -> None:
    source_path = Path(__file__).resolve().parents[2] / "src/vcc26/io/challenge_contract.py"
    assert "sorted(" not in source_path.read_text(encoding="utf-8")


def test_gene_axis_length_is_official() -> None:
    symbols = tuple(f"G{index:05d}" for index in range(N_GENES))
    assert_gene_axis(symbols)
    with pytest.raises(ContractError, match="18533"):
        assert_gene_axis(symbols[:-1])
    with pytest.raises(ContractError):
        assert_gene_axis(symbols + ("EXTRA",))


def test_gene_order_rejects_reordering() -> None:
    official = ("TNMD", "TSPAN6", "DPM1")
    assert_gene_order(official, official)
    with pytest.raises(ContractError, match="official axis"):
        assert_gene_order(tuple(sorted(official)), official)


def test_label_order_is_manifest_then_given_targets() -> None:
    manifest = {"contexts": ["C", "A"]}
    order = prediction_task_order(manifest, ["ZZZ", "AAA"])
    assert order == (("C", "ZZZ"), ("C", "AAA"), ("A", "ZZZ"), ("A", "AAA"))
    with pytest.raises(ContractError, match="control"):
        prediction_task_order(manifest, ["non-targeting"])


def test_official_shape_excludes_controls() -> None:
    assert N_GENES == 18_533
    assert N_TARGETS == 300
    assert N_CONTEXTS == 3
    assert CELLS_PER_TARGET == 400
    assert N_PREDICTED_CELLS == 360_000
    assert N_TARGETS * N_CONTEXTS * CELLS_PER_TARGET == N_PREDICTED_CELLS
    assert MAX_COUNTS_PER_CELL == 1_000_000
    assert MAX_STORED_SPARSE_ENTRIES == 4_750_000_000


def test_sparse_integer_counts_reject_floats_zeros_and_control_rows() -> None:
    ok = sparse.csr_matrix(
        ([1, 2], ([0, 1], [0, 1])),
        shape=(2, N_GENES),
        dtype=np.int32,
    )
    assert_prediction_matrix(ok, ["ABCD1", "ACLY"])

    stored_zero = sparse.csr_matrix(
        ([0, 1], ([0, 0], [0, 1])),
        shape=(1, N_GENES),
        dtype=np.int32,
    )
    floats = sparse.csr_matrix(
        ([1.5], ([0], [0])),
        shape=(1, N_GENES),
    )
    negative = sparse.csr_matrix(
        ([-1], ([0], [0])),
        shape=(1, N_GENES),
        dtype=np.int32,
    )
    column = floats.tocsc()
    with pytest.raises(ContractError):
        assert_prediction_matrix(stored_zero, ["ABCD1"])
    with pytest.raises(ContractError):
        assert_prediction_matrix(floats, ["ABCD1"])
    with pytest.raises(ContractError):
        assert_prediction_matrix(negative, ["ABCD1"])
    with pytest.raises(ContractError):
        assert_prediction_matrix(column, ["ABCD1"])
    with pytest.raises(ContractError, match="control"):
        assert_prediction_matrix(ok, ["ABCD1", "NTC"])
