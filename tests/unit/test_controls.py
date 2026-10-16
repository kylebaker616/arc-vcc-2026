from __future__ import annotations

import hashlib
import json
import zipfile
from datetime import date
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from vcc26.cli import main
from vcc26.errors import FinalControlsDownloadRefused, InspectError
from vcc26.io.controls import (
    build_control_stats_cache,
    build_source_manifest,
    inspect_controls,
    write_public_json,
)
from vcc26.io.phase import refuse_final_control_download
from vcc26.io.step_c01 import assemble_c01, redact_local_paths

pytestmark = [
    pytest.mark.filterwarnings("ignore:Transforming to str index"),
    pytest.mark.filterwarnings("ignore:Variable names are not unique"),
]

GENES = ["TNMD", "TSPAN6", "DPM1"]
TARGETS = ["ZZZ", "AAA"]
COUNTS = np.array(
    [
        [1, 0, 0],
        [2, 3, 0],
        [0, 0, 0],
        [4, 0, 1],
    ],
    dtype=np.float32,
)
MANIFEST_KEYS = {
    "season",
    "partition",
    "panel_id",
    "contexts",
    "pert_col",
    "context_col",
    "control_label",
    "n_genes",
    "n_constructs",
    "per_context",
    "cells_per_pert",
}
PER_CONTEXT_KEYS = {
    "n_perturbations",
    "control_cells",
    "ground_truth_cells",
    "n_ntc_ids",
}


def _write_h5ad(
    path: Path,
    matrix: np.ndarray,
    genes: list[str],
    *,
    file_label: str,
    obs_label: str | None = None,
    n_ntc: int = 2,
) -> None:
    n_cells = int(matrix.shape[0])
    frame = pd.DataFrame(
        {
            "target_gene": pd.Categorical(["non-targeting"] * n_cells),
            "context": pd.Categorical([obs_label or file_label] * n_cells),
            "ntc_id": pd.Categorical(
                [f"non-targeting-{index % n_ntc}" for index in range(n_cells)]
            ),
        }
    )
    adata = ad.AnnData(X=sparse.csr_matrix(np.asarray(matrix, dtype=np.float32)), obs=frame)
    adata.var_names = pd.Index(genes, dtype=object)
    adata.write_h5ad(path)


def write_bundle(
    root: Path,
    *,
    contexts: list[str],
    genes: list[str] | None = None,
    targets: list[str] | None = None,
    counts: dict[str, np.ndarray] | None = None,
    obs_labels: dict[str, str] | None = None,
    partition: str = "val",
    panel_id: str = "fixture-panel",
    n_ntc: int = 2,
) -> dict[str, object]:
    root.mkdir(parents=True, exist_ok=True)
    genes = list(GENES if genes is None else genes)
    targets = list(TARGETS if targets is None else targets)
    obs_labels = obs_labels or {}
    if counts is None:
        counts = {label: COUNTS for label in contexts}
    manifest: dict[str, object] = {
        "season": "2026",
        "partition": partition,
        "panel_id": panel_id,
        "contexts": contexts,
        "pert_col": "target_gene",
        "context_col": "context",
        "control_label": "non-targeting",
        "n_genes": len(genes),
        "n_constructs": len(targets),
        "per_context": {},
        "cells_per_pert": 400,
    }
    per_context: dict[str, dict[str, int]] = {}
    for label in contexts:
        matrix = np.asarray(counts[label], dtype=np.float32)
        per_context[label] = {
            "n_perturbations": len(targets),
            "control_cells": int(matrix.shape[0]),
            "ground_truth_cells": 0,
            "n_ntc_ids": n_ntc,
        }
        _write_h5ad(
            root / f"context_{label}.h5ad",
            matrix,
            genes,
            file_label=label,
            obs_label=obs_labels.get(label),
            n_ntc=n_ntc,
        )
    manifest["per_context"] = per_context
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    (root / "gene_names.csv").write_text("gene_name\n" + "\n".join(genes) + "\n", encoding="utf-8")
    (root / "pert_counts.csv").write_text(
        "target_gene\n" + "\n".join(targets) + "\n",
        encoding="utf-8",
    )
    return manifest


def _zip_bundle(root: Path, dest: Path, extra: list[tuple[str, bytes]] | None = None) -> None:
    names = ["manifest.json", "gene_names.csv", "pert_counts.csv"]
    names.extend(sorted(path.name for path in root.glob("context_*.h5ad")))
    with zipfile.ZipFile(dest, "w") as archive:
        for name in names:
            archive.write(root / name, arcname=name)
        for name, payload in extra or []:
            archive.writestr(name, payload)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    digest.update(path.read_bytes())
    return digest.hexdigest()


def test_synthetic_bundle_keeps_manifest_order_and_quantiles(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    manifest = write_bundle(bundle, contexts=["B", "A"])
    report = inspect_controls(bundle, sample_cells=8, chunk_rows=2)

    assert set(manifest) >= MANIFEST_KEYS
    per_context = manifest["per_context"]
    assert isinstance(per_context, dict)
    for block in per_context.values():
        assert set(block) >= PER_CONTEXT_KEYS
    assert report["context_labels"] == ["B", "A"]
    assert report["context_labels"] != sorted(report["context_labels"])
    assert report["stage"] == "validation"
    assert report["source_root_alias"] == "${VCC_DATA_ROOT}"
    assert report["gene_order_head"] == GENES
    assert report["target_order_head"] == TARGETS
    assert report["target_count"] == 2
    assert report["n_genes"] == 3
    assert report["gene_id_alignment"] is True
    assert report["warnings"] == []
    assert report["status"] == "pass"
    assert report["ground_truth_loaded"] is False
    assert report["read_mode"]["anndata_backed"] == "r"
    assert report["read_mode"]["csr_chunks"] is True
    assert report["read_mode"]["densified_full_matrix"] is False
    assert report["memory"]["limits_respected"] is True
    assert report["memory"]["peak_rss_bytes"] < report["memory"]["ram_limit_bytes"]
    assert report["read_mode"]["max_chunk_bytes_seen"] <= report["read_mode"]["max_chunk_bytes"]
    assert report["archive"]["members"] == [
        "manifest.json",
        "gene_names.csv",
        "pert_counts.csv",
        "context_B.h5ad",
        "context_A.h5ad",
    ]

    ctx = report["contexts"][0]
    assert ctx["context"] == "B"
    assert ctx["backed"] is True
    assert ctx["n_obs"] == 4
    assert ctx["n_vars"] == 3
    assert ctx["nnz"] == 5
    assert ctx["stored_dtype"] == "float32"
    assert ctx["counts_are_integers"] is True
    assert ctx["context_labels_observed"] == ["B"]
    assert ctx["library_size_quantiles"] == {
        "q0": 0,
        "q0.25": 0.75,
        "q0.5": 3,
        "q0.75": 5,
        "q1": 5,
    }
    assert ctx["detected_gene_quantiles"] == {
        "q0": 0,
        "q0.25": 0.75,
        "q0.5": 1.5,
        "q0.75": 2,
        "q1": 2,
    }
    assert ctx["sample_cells"] == 4
    assert ctx["sample_sparsity"] == ctx["sparsity"]
    assert ctx["sparsity"] == pytest.approx(1 - 5 / 12)
    assert ctx["alias"] == "${VCC_DATA_ROOT}/context_B.h5ad"
    assert ctx["sha256"] == _sha256(bundle / "context_B.h5ad")
    blob = json.dumps(report)
    assert "/Users/" not in blob
    assert "/home/" not in blob


def test_duplicate_genes_warn(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(
        bundle,
        contexts=["A"],
        genes=["TNMD", "TSPAN6", "TNMD"],
        counts={"A": np.array([[1, 0, 1], [0, 2, 0]], dtype=np.float32)},
    )
    report = inspect_controls(bundle)
    codes = [row["code"] for row in report["warnings"]]
    assert "duplicate_genes" in codes
    assert report["gene_id_alignment"] is True
    assert report["duplicate_gene_count"] == 1


def test_context_metadata_mismatch_warns(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"], obs_labels={"A": "Z"})
    report = inspect_controls(bundle)
    warning = next(
        row for row in report["warnings"] if row["code"] == "context_metadata_differs_from_manifest"
    )
    assert warning["expected"] == "A"
    assert warning["observed"] == ["Z"]


def test_non_integer_counts_warn(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(
        bundle,
        contexts=["A"],
        counts={"A": np.array([[1.5, 0, 0], [1, 0, 2]], dtype=np.float32)},
    )
    report = inspect_controls(bundle)
    warning = next(row for row in report["warnings"] if row["code"] == "raw_counts_not_integers")
    assert warning["reason"] == "fractional"
    assert report["contexts"][0]["counts_are_integers"] is False


def test_phase_switch_uses_manifest_order_and_blocks_early_download(tmp_path: Path) -> None:
    bundle = tmp_path / "final"
    write_bundle(
        bundle,
        contexts=["F", "D", "E"],
        partition="final",
        panel_id="fixture-final",
        counts={
            "F": np.array([[1, 0, 0]], dtype=np.float32),
            "D": np.array([[0, 2, 0]], dtype=np.float32),
            "E": np.array([[0, 0, 3]], dtype=np.float32),
        },
        n_ntc=1,
    )
    report = inspect_controls(bundle, sample_cells=1)
    assert report["stage"] == "final"
    assert report["context_labels"] == ["F", "D", "E"]
    assert report["source_root_alias"] == "${VCC_DATA_ROOT_FINAL}"
    assert report["target_count"] == 2
    assert report["phase_switch"]["final_download_attempted"] is False
    assert report["phase_switch"]["final_download_implemented"] is False
    assert report["phase_switch"]["final_controls_not_before"] == "2026-10-22"
    assert (
        report["phase_switch"]["target_panel"]
        == "pert_counts.csv inside the bundle for that phase"
    )
    manifest = build_source_manifest(report)
    assert manifest["stage"] == "final"
    assert manifest["contexts"] == ["F", "D", "E"]
    assert manifest["contains_cell_matrix"] is False

    with pytest.raises(FinalControlsDownloadRefused, match="2026-10-22"):
        refuse_final_control_download(date(2026, 10, 14))
    refuse_final_control_download(date(2026, 10, 22))

    phase_source = Path(__file__).resolve().parents[2].joinpath("src/vcc26/io/phase.py").read_text()
    controls_source = (
        Path(__file__).resolve().parents[2].joinpath("src/vcc26/io/controls.py").read_text()
    )
    assert "datasets download" not in phase_source
    assert "datasets download" not in controls_source
    assert "urlopen" not in phase_source
    assert ".toarray(" not in controls_source
    assert ".todense(" not in controls_source
    assert 'backed="r"' in controls_source


def test_zip_bundle_hashes_match_and_shape_is_enforced(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])
    archive_path = tmp_path / "vcc_2026_controls.zip"
    _zip_bundle(bundle, archive_path)
    from_dir = inspect_controls(bundle)
    from_zip = inspect_controls(archive_path)
    assert from_zip["files"][0]["sha256"] == from_dir["files"][0]["sha256"]
    assert from_zip["contexts"][0]["sha256"] == from_dir["contexts"][0]["sha256"]
    assert from_zip["archive"]["container"] == "zip"
    assert "/Users/" not in json.dumps(from_zip)

    extra = tmp_path / "extra.zip"
    _zip_bundle(bundle, extra, extra=[("notes.txt", b"no")])
    with pytest.raises(InspectError, match="archive members"):
        inspect_controls(extra)

    unsafe = tmp_path / "unsafe.zip"
    with zipfile.ZipFile(unsafe, "w") as archive:
        archive.writestr("../manifest.json", b"{}")
    with pytest.raises(InspectError, match="flat file"):
        inspect_controls(unsafe)


def test_directory_archive_must_match_extracted_files(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])
    archive_path = bundle / "vcc_2026_controls.zip"
    _zip_bundle(bundle, archive_path)
    report = inspect_controls(bundle)
    names = {row["name"] for row in report["files"]}
    assert "vcc_2026_controls.zip" in names
    assert report["archive"]["zip_present"] is True

    broken = tmp_path / "broken"
    write_bundle(broken, contexts=["A"])
    _zip_bundle(broken, broken / "vcc_2026_controls.zip", extra=[("notes.txt", b"x")])
    with pytest.raises(InspectError, match="archive members"):
        inspect_controls(broken)


def test_cli_writes_manifest_cache_and_refuses_home_paths(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A", "C"])
    out = tmp_path / "controls_A_B_C.json"
    manifest_out = tmp_path / "validation.json"
    cache_out = tmp_path / "cache.json"
    assert (
        main(
            [
                "inspect-controls",
                "--bundle",
                str(bundle),
                "--out",
                str(out),
                "--manifest-out",
                str(manifest_out),
                "--cache",
                str(cache_out),
                "--sample-cells",
                "4",
            ]
        )
        == 0
    )
    report = json.loads(out.read_text(encoding="utf-8"))
    manifest = json.loads(manifest_out.read_text(encoding="utf-8"))
    cache = json.loads(cache_out.read_text(encoding="utf-8"))
    assert manifest["stage"] == "validation"
    assert manifest["hash_provenance"]["gene_names.csv"]["sha256"]
    assert manifest["source_root_alias"] == "${VCC_DATA_ROOT}"
    assert cache["contains_expression_matrix"] is False
    assert cache["format"] == "vcc26.control_stats.v1"
    assert cache["contexts"][0]["library_size_quantiles"]["q1"] == 5
    assert "X" not in cache
    for text in (out.read_text(), manifest_out.read_text(), cache_out.read_text()):
        assert "/Users/" not in text
        assert "/home/" not in text
    assert build_control_stats_cache(report)["n_genes"] == 3
    with pytest.raises(InspectError, match="home-directory"):
        write_public_json(tmp_path / "leak.json", {"path": "/Users/example/controls"})


def test_backed_read_does_not_densify(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])

    def refuse_dense(self: sparse.csr_matrix, *args: object, **kwargs: object) -> np.ndarray:
        raise AssertionError(f"densified shape {self.shape}")

    monkeypatch.setattr(sparse.csr_matrix, "toarray", refuse_dense)
    monkeypatch.setattr(sparse.csr_matrix, "todense", refuse_dense)
    report = inspect_controls(bundle, sample_cells=4, chunk_rows=2)
    assert report["contexts"][0]["sample_nnz"] == 5


def test_dense_matrix_is_refused(tmp_path: Path) -> None:
    bundle = tmp_path / "controls"
    write_bundle(bundle, contexts=["A"])
    dense = ad.AnnData(
        X=np.zeros((4, 3), dtype=np.float32),
        obs=pd.DataFrame(
            {
                "target_gene": ["non-targeting"] * 4,
                "context": ["A"] * 4,
                "ntc_id": ["non-targeting-0"] * 4,
            }
        ),
    )
    dense.var_names = GENES
    dense.write_h5ad(bundle / "context_A.h5ad")
    with pytest.raises(InspectError, match="csr_matrix"):
        inspect_controls(bundle)


def test_c01_document_keeps_manifest_excerpt_and_redacts_paths() -> None:
    report = {
        "status": "pass",
        "manifest": {"contexts": ["A", "B", "C"], "panel_id": "vcc2026-val-1"},
        "memory": {
            "limits_respected": True,
            "peak_rss_bytes": 10,
            "ram_limit_bytes": 20,
        },
        "read_mode": {"densified_full_matrix": False},
        "stage": "validation",
        "panel_id": "vcc2026-val-1",
        "context_labels": ["A", "B", "C"],
        "context_label_source": "phase_manifest",
        "n_genes": 3,
        "target_count": 2,
        "gene_order_sha256": "abc",
        "gene_order_head": ["TNMD"],
        "gene_order_tail": ["DPM1"],
        "gene_id_alignment": True,
        "files": [],
        "archive": {},
        "contexts": [],
        "warnings": [],
        "phase_switch": {"final_download_attempted": False},
        "duration_s": 1.0,
    }
    document = assemble_c01(
        report,
        commands=[{"command": "vcc --version", "exit_code": 0, "output": "vcc 0.2.2"}],
        git_info={"sha": None, "diff_summary": "pending", "commit_created": False},
        inspect_command={"command": "vcc26 inspect-controls", "exit_code": 0, "outcome": "ok"},
    )
    assert document["official_manifest_excerpt"]["contexts"] == ["A", "B", "C"]
    assert document["memory_limits_respected"] is True
    assert document["resources"]["gpu_hours"] == 0
    redacted = redact_local_paths("bundle /Users/example/vcc-data/context_A.h5ad")
    assert "/Users/" not in redacted
    assert redacted.startswith("bundle ${HOME}")
