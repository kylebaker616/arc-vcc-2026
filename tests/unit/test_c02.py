from __future__ import annotations

import ast
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

from vcc26.contracts import ResponsePrediction
from vcc26.errors import ContractError, LeakageError
from vcc26.fixture.smoke import run_tiny_smoke
from vcc26.fixture.spec import (
    TINY_CELLS_PER_TARGET,
    TINY_CONTEXTS,
    TINY_CONTROLS_PER_CONTEXT,
    TINY_N_GENES,
    TINY_TARGETS,
    predicted_cells,
    tiny_genes,
)
from vcc26.inference.decode import sample_counts
from vcc26.inference.leakage import fresh_interpreter_proof, static_inference_graph
from vcc26.inference.memory import fixture_density_estimate, vcc_sample_decision
from vcc26.inference.mock_predict import load_coefficients, predict_lfc
from vcc26.io.challenge_contract import (
    CELLS_PER_TARGET,
    N_CONTEXTS,
    N_GENES,
    N_PREDICTED_CELLS,
    N_TARGETS,
)
from vcc26.io.contract_check import inspect_panel_metadata, validate_contract
from vcc26.io.controls import LOCAL_RAM_LIMIT_BYTES, _sha256, _symbol_hash, write_public_json
from vcc26.io.csr_writer import (
    as_count_csr,
    assert_count_matrix,
    combine_shards,
    write_shard,
)
from vcc26.model.coefficient_io import CANARY
from vcc26.model.mock_fit import coefficient_document, fit_mock, public_control_summary
from vcc26.train_labels.synthetic import build_synthetic_training

_SCORE_WORDS = ("PDS", "EXPR", "JAC", "NMAE", "FID", "REACH")


def test_fixture_order_is_the_spec_order() -> None:
    assert TINY_CONTEXTS == ("CTX_B", "CTX_A")
    assert TINY_TARGETS == ("TGT_B", "TGT_A")
    assert TINY_CONTEXTS != tuple(sorted(TINY_CONTEXTS))
    assert TINY_TARGETS != tuple(sorted(TINY_TARGETS))
    genes = tiny_genes()
    assert len(genes) == TINY_N_GENES
    assert genes[0] == "G01"
    assert genes[1] == "G00"
    assert predicted_cells() == 40
    assert TINY_CONTROLS_PER_CONTEXT == 10
    assert TINY_CELLS_PER_TARGET == 10


def test_mock_coefficients_vary_and_omit_labels(tmp_path: Path) -> None:
    bundle = build_synthetic_training(0)
    assert bundle.control_counts["CTX_B"].shape == (10, 40)
    assert set(bundle.perturbation_labels) == {
        (context, target) for context in TINY_CONTEXTS for target in TINY_TARGETS
    }
    document = coefficient_document(fit_mock(bundle))
    path = tmp_path / "coefficients.json"
    write_public_json(path, document)
    text = path.read_text(encoding="utf-8")
    assert CANARY not in text
    assert "perturbation_labels" not in json.loads(text)
    loaded = load_coefficients(path)
    base = predict_lfc(loaded, TINY_CONTEXTS[0], TINY_TARGETS[0])
    by_target = predict_lfc(loaded, TINY_CONTEXTS[0], TINY_TARGETS[1])
    by_context = predict_lfc(loaded, TINY_CONTEXTS[1], TINY_TARGETS[0])
    assert not np.allclose(base, by_target)
    assert not np.allclose(base, by_context)
    summary = public_control_summary(bundle)
    assert "control_counts" not in summary
    assert summary["contains_control_count_matrix"] is False
    with pytest.raises(LeakageError):
        load_coefficients_text = dict(document)
        load_coefficients_text["canary"] = CANARY
        rejected = tmp_path / "rejected.json"
        write_public_json(rejected, load_coefficients_text)
        load_coefficients(rejected)


def test_decoder_is_seeded_nonnegative_and_capped() -> None:
    mean = np.linspace(0.2, 3.0, TINY_N_GENES)
    library = np.array([500, 700, 650], dtype=np.int64)
    first = sample_counts(mean, library, 10, 5)
    second = sample_counts(mean, library, 10, 5)
    other = sample_counts(mean, library, 10, 6)
    assert sparse.isspmatrix_csr(first)
    assert first.dtype == np.int32
    assert first.shape == (10, 40)
    assert np.array_equal(first.data, second.data)
    assert np.array_equal(first.indices, second.indices)
    assert not np.array_equal(first.data, other.data)
    assert np.all(first.data > 0)
    assert int(first.sum()) > 0
    with pytest.raises(ContractError, match="360,000"):
        sample_counts(mean, library, 65, 0)
    with pytest.raises(ContractError, match="fixture cap"):
        sample_counts(np.ones(257), library, 4, 0)


def test_writer_strips_zeros_and_rejects_nan_and_depth(tmp_path: Path) -> None:
    raw = sparse.csr_matrix(
        ([0, 4, 5], ([0, 0, 0], [0, 1, 2])),
        shape=(1, 3),
        dtype=np.int32,
    )
    cleaned = as_count_csr(raw)
    assert cleaned.nnz == 2
    assert np.all(cleaned.data > 0)
    genes = ("G1", "G0", "G2")
    write_shard(
        tmp_path / "shards",
        index=0,
        matrix=raw,
        context="CTX_B",
        target_gene="TGT_B",
        genes=genes,
    )
    stored = sparse.load_npz(tmp_path / "shards" / "shard_0000.npz")
    assert stored.nnz == 2
    nan = sparse.csr_matrix(np.array([[1.0, np.nan, 2.0]]))
    with pytest.raises(ContractError, match="NaN"):
        as_count_csr(nan)
    huge = sparse.csr_matrix(np.array([[1_000_001]], dtype=np.int32))
    with pytest.raises(ContractError, match="1000000"):
        assert_count_matrix(as_count_csr(huge), ["TGT_B"], n_genes=1)
    empty = sparse.csr_matrix((1, 1), dtype=np.int32)
    with pytest.raises(ContractError, match="positive depth"):
        assert_count_matrix(as_count_csr(empty), ["TGT_B"], n_genes=1)


def test_writer_obs_var_and_manifest_order(tmp_path: Path) -> None:
    genes = tiny_genes()
    directory = tmp_path / "shards"
    index = 0
    for context in TINY_CONTEXTS:
        for target in TINY_TARGETS:
            block = np.full((TINY_CELLS_PER_TARGET, TINY_N_GENES), 3, dtype=np.int32)
            counts = sparse.csr_matrix(block)
            write_shard(
                directory,
                index=index,
                matrix=counts,
                context=context,
                target_gene=target,
                genes=genes,
            )
            index += 1
    out = tmp_path / "prediction.h5ad"
    adata = combine_shards(directory, out, contexts=TINY_CONTEXTS, targets=TINY_TARGETS)
    assert tuple(adata.obs.columns) == ("context", "target_gene")
    assert tuple(adata.var_names) == genes
    assert adata.n_obs == predicted_cells()
    assert list(adata.obs["context"].iloc[:10]) == ["CTX_B"] * 10
    assert list(adata.obs["target_gene"].iloc[:10]) == ["TGT_B"] * 10
    assert list(adata.obs["context"].iloc[10:20]) == ["CTX_B"] * 10
    assert list(adata.obs["target_gene"].iloc[10:20]) == ["TGT_A"] * 10
    assert int(adata.X.sum()) == predicted_cells() * TINY_N_GENES * 3
    assert not hasattr(adata.X, "toarray") or sparse.issparse(adata.X)


def test_smoke_is_reproducible_score_free_and_label_isolated(tmp_path: Path) -> None:
    health = run_tiny_smoke(
        out_dir=tmp_path / "once",
        seed=0,
        out_label="fixture-tiny",
        available_bytes=1_000_000,
    )
    assert health["status"] == "pass", health["failures"]
    assert health["reproducible"] is True
    assert health["official_submission"] is False
    assert health["scores_computed"] is False
    assert health["matrix"]["n_obs"] == 40
    assert health["matrix"]["n_vars"] == 40
    assert health["matrix"]["stored_zeros"] == 0
    assert health["matrix"]["var_matches_spec"] is True
    assert health["matrix"]["context_order"] == ["CTX_B", "CTX_A"]
    assert health["matrix"]["obs_columns"] == ["context", "target_gene"]
    assert health["predictor"]["varies_by_context"] is True
    assert health["predictor"]["varies_by_target"] is True
    assert health["predictor"]["contains_perturbation_labels"] is False
    assert health["decoder"]["copied_control_rows"] == 0
    assert health["decoder"]["control_relative_mean_correlation_min"] >= 0.85
    assert health["leakage"]["static"]["passed"] is True
    assert health["leakage"]["fresh_interpreter"]["passed"] is True
    assert health["leakage"]["canary_absent_from_inference_outputs"] is True
    assert health["memory"]["allocated"] is False
    assert health["memory"]["warning"]
    assert health["vcc_sample"]["ran"] is False
    assert health["vcc_sample"]["trained"] is False
    assert health["vcc_sample"]["competitive"] is False
    text = json.dumps(health)
    for word in _SCORE_WORDS:
        assert word not in text
    assert CANARY not in text
    labels = (tmp_path / "once" / "train" / "training_labels.json").read_text(encoding="utf-8")
    assert CANARY in labels
    inference_text = (tmp_path / "once" / "inference_inputs" / "coefficients.json").read_text(
        encoding="utf-8"
    )
    inference_document = json.loads(inference_text)
    assert CANARY not in inference_text
    assert "perturbation_labels" not in inference_document
    assert inference_document["contains_perturbation_labels"] is False


def test_second_smoke_matches_the_shard_hash(tmp_path: Path) -> None:
    first = run_tiny_smoke(
        out_dir=tmp_path / "a",
        seed=0,
        out_label="fixture-tiny",
        available_bytes=1,
    )
    second = run_tiny_smoke(
        out_dir=tmp_path / "b",
        seed=0,
        out_label="fixture-tiny",
        available_bytes=1,
    )
    assert first["shard_sha256"] == second["shard_sha256"]
    third = run_tiny_smoke(
        out_dir=tmp_path / "c",
        seed=1,
        out_label="fixture-tiny",
        available_bytes=1,
    )
    assert third["shard_sha256"] != first["shard_sha256"]


def test_inference_process_does_not_import_labels(repo_root: Path) -> None:
    graph = static_inference_graph()
    assert graph["passed"] is True
    proof = fresh_interpreter_proof()
    assert proof["passed"] is True, proof
    source = (repo_root / "src/vcc26/inference/stage.py").read_text(encoding="utf-8")
    tree = ast.parse(source)
    imported: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported.extend(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported.append(node.module)
    assert "vcc26.train_labels" not in imported
    assert "vcc26.train_labels.synthetic" not in imported
    assert "vcc26.model.mock_fit" not in imported


def test_inference_run_does_not_open_the_label_file(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    out = tmp_path / "fixture"
    bundle = build_synthetic_training(0)
    fitted = fit_mock(bundle)
    from vcc26.fixture.smoke import publish_training

    publish_training(bundle, fitted, out)
    label_path = out / "train" / "training_labels.json"
    opened: list[str] = []
    real_open = open

    def spy(file: object, *args: object, **kwargs: object) -> object:
        opened.append(str(file))
        return real_open(file, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr("builtins.open", spy)
    from vcc26.inference.stage import run_inference

    run_inference(
        coefficients_path=out / "inference_inputs" / "coefficients.json",
        control_summary_path=out / "inference_inputs" / "control_summary.json",
        shard_dir=out / "shards",
        out_h5ad=out / "prediction.h5ad",
        seed=0,
    )
    assert str(label_path) not in opened
    assert label_path.read_text(encoding="utf-8").find(CANARY) >= 0


def test_density_warning_does_not_allocate() -> None:
    estimate = fixture_density_estimate(nnz=400, n_cells=40, n_genes=40)
    assert estimate["allocated"] is False
    assert estimate["estimated_sparse_csr_bytes"] > LOCAL_RAM_LIMIT_BYTES
    assert estimate["warning"]
    decision = vcc_sample_decision(available_bytes=1_000_000_000)
    assert decision["memory_permits"] is False
    assert decision["ran"] is False
    assert decision["trained"] is False
    assert decision["competitive"] is False
    allowed = vcc_sample_decision(
        available_bytes=64 * 1024**3,
        ram_limit_bytes=64 * 1024**3,
    )
    assert allowed["memory_permits"] is True


def test_sample_runner_cannot_be_labeled_trained(tmp_path: Path) -> None:
    calls: list[str] = []

    def runner() -> dict[str, object]:
        calls.append("ran")
        return {"ran": True, "exit_code": 0}

    health = run_tiny_smoke(
        out_dir=tmp_path / "sample",
        seed=0,
        out_label="fixture-tiny",
        available_bytes=64 * 1024**3,
        ram_limit_bytes=64 * 1024**3,
        sample_runner=runner,
    )
    assert calls == ["ran"]
    assert health["vcc_sample"]["ran"] is True
    assert health["vcc_sample"]["trained"] is False
    assert health["vcc_sample"]["competitive"] is False
    assert health["vcc_sample"]["claimed_as_submission"] is False


def test_validate_contract_uses_c01_metadata_without_cells(repo_root: Path) -> None:
    report = validate_contract(
        source_manifest=repo_root / "data/manifests/validation.json",
        bundle=None,
    )
    assert report["status"] == "pass"
    assert report["n_genes"] == N_GENES == 18_533
    assert report["n_targets"] == N_TARGETS == 300
    assert report["cells_per_pert"] == CELLS_PER_TARGET == 400
    assert report["official_cell_count_metadata"] == N_PREDICTED_CELLS == 360_000
    assert report["model_cells_constructed"] == 0
    assert report["h5ad_opened"] is False
    assert report["memory"]["allocated"] is False
    assert report["context_labels"] == ["A", "B", "C"]
    assert len(report["context_labels"]) == N_CONTEXTS


def test_panel_check_stats_h5ad_without_reading_it(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    genes = ["G01", "G00"]
    targets = ["TGT_B", "TGT_A"]
    gene_text = "gene_name\n" + "\n".join(genes) + "\n"
    (tmp_path / "gene_names.csv").write_text(gene_text, encoding="utf-8")
    (tmp_path / "pert_counts.csv").write_text(
        "target_gene\n" + "\n".join(targets) + "\n",
        encoding="utf-8",
    )
    manifest = {
        "contexts": ["CTX_B", "CTX_A"],
        "n_genes": 2,
        "n_constructs": 2,
        "pert_col": "target_gene",
    }
    (tmp_path / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    h5ad = tmp_path / "context_CTX_B.h5ad"
    payload = b"do-not-parse-this-matrix"
    h5ad.write_bytes(payload)
    recorded = {
        "contexts": ["CTX_B", "CTX_A"],
        "gene_order_sha256": _symbol_hash(genes),
        "target_order_sha256": _symbol_hash(targets),
        "hash_provenance": {
            "manifest.json": {
                "sha256": _sha256(tmp_path / "manifest.json"),
                "bytes": (tmp_path / "manifest.json").stat().st_size,
            },
            "gene_names.csv": {
                "sha256": _sha256(tmp_path / "gene_names.csv"),
                "bytes": (tmp_path / "gene_names.csv").stat().st_size,
            },
            "pert_counts.csv": {
                "sha256": _sha256(tmp_path / "pert_counts.csv"),
                "bytes": (tmp_path / "pert_counts.csv").stat().st_size,
            },
            "context_CTX_B.h5ad": {"sha256": "unused", "bytes": len(payload)},
        },
    }
    opened: list[str] = []
    real_open = open

    def spy(file: object, *args: object, **kwargs: object) -> object:
        name = str(file)
        if name.endswith(".h5ad") or name.endswith(".zip"):
            raise AssertionError(name)
        opened.append(name)
        return real_open(file, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr("builtins.open", spy)
    live = inspect_panel_metadata(tmp_path, recorded)
    assert live["issues"] == []
    assert live["h5ad_opened"] is False
    assert live["h5ad_bytes_read"] == 0
    assert h5ad.read_bytes() == payload
    assert not any(name.endswith(".h5ad") for name in opened)


def test_fixture_response_is_not_an_official_submission() -> None:
    genes = tiny_genes()
    zeros = np.zeros(len(genes), dtype=np.float64)
    prediction = ResponsePrediction(
        genes=genes,
        mean_cpm=zeros,
        lfc=zeros.copy(),
        p_de=zeros.copy(),
        sign_confidence=zeros.copy(),
        dispersion=np.ones(len(genes)),
        detection_rate=zeros.copy(),
        input_data_origin="tiny-engineering-fixture",
        fold_ids=("fixture-tiny",),
        provenance={"checkpoint": "mock-ridge"},
        official_axis=False,
    )
    assert prediction.provenance["official_submission"] is False
    assert prediction.provenance["engineering_fixture"] is True
    with pytest.raises(ContractError):
        ResponsePrediction(
            genes=genes,
            mean_cpm=zeros,
            lfc=zeros.copy(),
            p_de=zeros.copy(),
            sign_confidence=zeros.copy(),
            dispersion=np.ones(len(genes)),
            detection_rate=zeros.copy(),
            input_data_origin="tiny-engineering-fixture",
            fold_ids=("fixture-tiny",),
            provenance={"checkpoint": "mock-ridge"},
        )


def test_smoke_and_validate_cli(
    tmp_path: Path,
    repo_root: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(repo_root)
    from vcc26.cli import main

    health = tmp_path / "health.json"
    code = main(
        [
            "smoke",
            "--fixture",
            "tiny",
            "--out",
            str(tmp_path / "out"),
            "--health-out",
            str(health),
            "--out-label",
            "fixture-tiny",
            "--seed",
            "0",
            "--available-bytes",
            "1000",
        ]
    )
    assert code == 0
    document = json.loads(health.read_text(encoding="utf-8"))
    assert document["status"] == "pass"
    assert document["reproducible"] is True
    contract_out = tmp_path / "contract.json"
    code = main(
        [
            "validate-contract",
            "--manifest",
            str(repo_root / "data/manifests/validation.json"),
            "--out",
            str(contract_out),
        ]
    )
    assert code == 0
    contract = json.loads(contract_out.read_text(encoding="utf-8"))
    assert contract["model_cells_constructed"] == 0
    assert contract["h5ad_opened"] is False


def test_fresh_import_script_uses_this_interpreter() -> None:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(Path(__file__).resolve().parents[2] / "src")
    proc = subprocess.run(
        [sys.executable, "-c", "import vcc26.inference.stage; print('ok')"],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == "ok"
