from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from vcc26.cli import main
from vcc26.errors import InspectError
from vcc26.io.assay import (
    REPORTED_INTENDED_MEDIAN_UMIS,
    audit_controls,
    scientific_document,
    write_controls_summary_csv,
)
from vcc26.io.controls import _num, _symbol_hash

pytestmark = [
    pytest.mark.filterwarnings("ignore:Transforming to str index"),
    pytest.mark.filterwarnings("ignore:Variable names are not unique"),
]

_FIXTURES = importlib.util.spec_from_file_location(
    "vcc_test_controls_fixtures",
    Path(__file__).with_name("test_controls.py"),
)
assert _FIXTURES is not None and _FIXTURES.loader is not None
_controls = importlib.util.module_from_spec(_FIXTURES)
_FIXTURES.loader.exec_module(_controls)
COUNTS = _controls.COUNTS
GENES = _controls.GENES
_write_h5ad = _controls._write_h5ad
write_bundle = _controls.write_bundle

COUNTS_B = np.array(
    [
        [0, 0, 5],
        [0, 1, 0],
        [0, 2, 2],
        [0, 0, 0],
    ],
    dtype=np.float32,
)


def _document(bundle: Path, **kwargs: object) -> dict[str, object]:
    return scientific_document(audit_controls(bundle, **kwargs))


def _lists(value: object):
    if isinstance(value, list):
        yield value
        for item in value:
            yield from _lists(item)
    elif isinstance(value, dict):
        for item in value.values():
            yield from _lists(item)


def test_summary_is_deterministic_and_keeps_literature_depth_separate(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A", "B"], counts={"A": COUNTS, "B": COUNTS_B})
    first = _document(bundle)
    second = _document(bundle)
    assert json.dumps(first, sort_keys=True) == json.dumps(second, sort_keys=True)

    csv_a = tmp_path / "a.csv"
    csv_b = tmp_path / "b.csv"
    write_controls_summary_csv(csv_a, first)
    write_controls_summary_csv(csv_b, second)
    assert csv_a.read_text(encoding="utf-8") == csv_b.read_text(encoding="utf-8")

    depth = first["comparison"][0]["library_depth"]
    assert depth["constant_20000_applied"] is False
    assert depth["reported_per_cell_constant"] is False
    assert depth["reported_experiment_target_median_umis"] == REPORTED_INTENDED_MEDIAN_UMIS
    assert depth["measured_median"] != REPORTED_INTENDED_MEDIAN_UMIS
    assert depth["approximation"] is False
    assert depth["statistic_scope"] == "exact_all_cells"
    assert depth["depth_model"] == "empirical_per_context_distribution"
    zero = first["comparison"][0]["fraction_zero"]
    detected = first["comparison"][0]["detected_genes_per_cell"]
    assert zero["approximation"] is False
    assert zero["statistic_scope"] == "exact_all_entries"
    assert detected["approximation"] is False
    assert detected["statistic_scope"] == "exact_all_cells"
    claims = first["reported_experimental_metadata"]["literature"]["claims"]
    claim = claims["intended_library_depth"]
    assert claim["measured_in_this_step"] is False
    assert claim["applied_as_decoder_constant"] is False
    measured_text = first["handoff"]["independently_measured_control_summaries"]
    assert str(depth["measured_median"]) in measured_text
    assert "20,000" in first["handoff"]["reported_experimental_metadata"]
    order = first["independently_measured"]["official_gene_order"]
    assert order["exact_order"] == GENES
    assert order["sha256"] == _symbol_hash(GENES)
    assert first["independently_measured"]["target_panel"]["count"] == 2
    assert [row["context"] for row in first["comparison"]] == ["A", "B"]
    assert (
        first["comparison"][0]["library_depth"]["measured_median"]
        != first["comparison"][1]["library_depth"]["measured_median"]
    )


def test_streaming_matches_sparse_reductions_without_densifying(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    matrix = sparse.csr_matrix(COUNTS)
    library = np.asarray(matrix.sum(axis=1)).ravel()
    detected = np.diff(matrix.indptr).astype(np.float64)
    quantiles = np.quantile(library, [0.1, 0.25, 0.5, 0.75, 0.9])
    detected_median = float(np.quantile(detected, 0.5))
    positive = int(np.count_nonzero(matrix.data > 0))
    fraction_zero = 1.0 - positive / (matrix.shape[0] * matrix.shape[1])
    n_measured = int(np.count_nonzero(np.asarray(matrix.getnnz(axis=0)).ravel()))

    def refuse_dense(self: sparse.csr_matrix, *args: object, **kwargs: object) -> np.ndarray:
        raise AssertionError(f"densified shape {self.shape}")

    monkeypatch.setattr(sparse.csr_matrix, "toarray", refuse_dense)
    monkeypatch.setattr(sparse.csr_matrix, "todense", refuse_dense)
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])
    report = _document(bundle, chunk_rows=2)
    depth = report["comparison"][0]["library_depth"]["measured_quantiles"]
    assert depth["q0.1"] == _num(float(quantiles[0]))
    assert depth["q0.25"] == _num(float(quantiles[1]))
    assert depth["q0.5"] == _num(float(quantiles[2]))
    assert depth["q0.75"] == _num(float(quantiles[3]))
    assert depth["q0.9"] == _num(float(quantiles[4]))
    assert report["comparison"][0]["fraction_zero"]["measured"] == _num(fraction_zero)
    assert report["comparison"][0]["detected_genes_per_cell"]["measured_median"] == _num(
        detected_median
    )
    assert report["comparison"][0]["genes"]["n_measured"] == n_measured
    assert report["read_mode"]["densified_full_matrix"] is False
    assert report["read_mode"]["anndata_backed"] == "r"
    guides = report["independently_measured"]["contexts"][0]["guide_depth"]
    assert guides["guessed"] is False
    assert guides["available"] is True
    assert guides["n_guides"] == 2
    assert guides["across_guides"]["variation_defined"] is True
    assert all(item != [1, 5, 0, 5] for item in _lists(report))
    assert all(item != [1.0, 5.0, 0.0, 5.0] for item in _lists(report))


def test_oversize_chunk_is_refused_before_read(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])
    reads: list[str] = []
    original = h5py.Dataset.__getitem__

    def tracked(self: h5py.Dataset, key: object) -> object:
        reads.append(self.name)
        return original(self, key)

    monkeypatch.setattr(h5py.Dataset, "__getitem__", tracked)
    with pytest.raises(InspectError, match="not reading"):
        audit_controls(bundle, max_chunk_bytes=1)
    assert not any(name.endswith("/data") or name.endswith("/indices") for name in reads)


def test_dense_matrix_is_refused(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])
    dense = ad.AnnData(X=np.zeros((4, 3), dtype=np.float32))
    dense.var_names = GENES
    dense.write_h5ad(bundle / "context_A.h5ad")
    reads: list[str] = []
    original = h5py.Dataset.__getitem__

    def tracked(self: h5py.Dataset, key: object) -> object:
        reads.append(self.name)
        return original(self, key)

    monkeypatch.setattr(h5py.Dataset, "__getitem__", tracked)
    with pytest.raises(InspectError, match="csr_matrix"):
        audit_controls(bundle)
    assert "/X" not in reads


def test_gene_order_mismatch_is_flagged_without_reordering(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])
    matrix = np.array(
        [
            [0, 1, 0],
            [0, 0, 2],
            [0, 0, 0],
            [0, 3, 0],
        ],
        dtype=np.float32,
    )
    swapped = ["DPM1", "TSPAN6", "TNMD"]
    _write_h5ad(bundle / "context_A.h5ad", matrix, swapped, file_label="A")
    report = _document(bundle)
    genes = report["comparison"][0]["genes"]
    measured = report["independently_measured"]["contexts"][0]["genes"]
    assert genes["order_matches_official"] is False
    assert genes["first_mismatch_index"] == 0
    assert genes["never_detected_is_official_axis_mask"] is False
    assert measured["never_detected_head"] == ["DPM1"]
    assert measured["n_missing_from_axis"] == 0
    assert report["independently_measured"]["official_gene_order"]["exact_order"] == GENES
    assert "gene_order_mismatch" in {row["code"] for row in report["warnings"]}


def test_missing_guide_field_is_not_invented(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])
    frame = pd.DataFrame(
        {
            "target_gene": pd.Categorical(["non-targeting"] * 4),
            "context": pd.Categorical(["A"] * 4),
        }
    )
    adata = ad.AnnData(X=sparse.csr_matrix(np.asarray(COUNTS, dtype=np.float32)), obs=frame)
    adata.var_names = pd.Index(GENES, dtype=object)
    adata.write_h5ad(bundle / "context_A.h5ad")
    report = _document(bundle)
    guide = report["independently_measured"]["contexts"][0]["guide_depth"]
    assert guide["available"] is False
    assert guide["guessed"] is False
    assert guide["per_guide"] == []
    assert guide["n_guides"] is None
    assert report["comparison"][0]["guides"]["present"] is False
    assert "non-targeting-0" not in json.dumps(report)
    assert any(
        row["field"] == "ntc_id" and row["context"] == "A" and row["guessed"] is False
        for row in report["missing_fields"]
    )


def test_context_labels_follow_manifest_and_identity_stays_empty(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["C", "A"], counts={"C": COUNTS, "A": COUNTS_B})
    report = _document(bundle)
    assert report["context_labels"] == ["C", "A"]
    assert report["context_label_source"] == "phase_manifest"
    assert [row["context"] for row in report["comparison"]] == ["C", "A"]
    for row in report["comparison"]:
        assert row["cell_line"] is None
        assert row["cell_line_inferred"] is False
        assert row["tissue"] is None
        assert row["disease_status"] is None
    fields = {row["field"] for row in report["missing_fields"]}
    assert {"cell_line", "tissue", "disease_status", "knockdown_efficiency"} <= fields
    text = json.dumps(report)
    for name in ("K562", "RPE1", "H1"):
        assert name not in text


def test_cli_writes_summaries_without_home_paths_or_cells(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])
    json_out = tmp_path / "controls_summary.json"
    csv_out = tmp_path / "controls_summary.csv"
    step_out = tmp_path / "C01A.json"
    assert (
        main(
            [
                "assay-controls",
                "--bundle",
                str(bundle),
                "--json-out",
                str(json_out),
                "--csv-out",
                str(csv_out),
                "--step-out",
                str(step_out),
            ]
        )
        == 0
    )
    for path in (json_out, csv_out, step_out):
        text = path.read_text(encoding="utf-8")
        assert "/Users/" not in text
        assert "/home/" not in text
    summary = json.loads(json_out.read_text(encoding="utf-8"))
    step = json.loads(step_out.read_text(encoding="utf-8"))
    assert "resources" not in summary
    assert summary["independently_measured"]["official_gene_order"]["exact_order"] == GENES
    assert summary["raw_cells_in_artifact"] is False
    header = csv_out.read_text(encoding="utf-8").splitlines()[0]
    assert "measured_library_depth_median" in header.split(",")
    assert "reported_intended_median_umis" in header.split(",")
    assert step["step"] == "C01A"
    assert step["replaces_c01"] is False
    assert step["resources"]["gpu_hours"] == 0
    assert step["resources"]["cost_usd"] == 0
    assert step["resources"]["peak_rss_bytes"] > 0
    assert step["memory_limits_respected"] is True
    assert step["model_trained"] is False
    assert step["cloud_compute_rented"] is False
    assert step["submission_attempted"] is False
    assert step["gate01"]["blocker_if_guide_labels_absent"] is False
    assert "reported_experimental_metadata" in step["handoff"]
    assert "independently_measured_control_summaries" in step["handoff"]
