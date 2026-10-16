from __future__ import annotations

import ast
import sys
from pathlib import Path

import pytest

from vcc26.errors import LeakageError
from vcc26.pipeline.boundaries import DataRef, screen_inference_inputs
from vcc26.pipeline.predict import main as predict_main
from vcc26.pipeline.predict import run_predict
from vcc26.pipeline.train import PROCESS as TRAIN_PROCESS
from vcc26.pipeline.train import run_train
from vcc26.seed import deterministic_draws


def test_deterministic_seed_repeats() -> None:
    import numpy as np

    first = deterministic_draws(7, 8)
    second = deterministic_draws(7, 8)
    other = deterministic_draws(8, 8)
    assert np.array_equal(first, second)
    assert not np.array_equal(first, other)


def test_predict_rejects_experimental_response_role_before_reading() -> None:
    seen: list[str] = []

    def reader(ref: DataRef) -> None:
        seen.append(ref.uri)

    with pytest.raises(LeakageError, match="experimental perturbation-response"):
        screen_inference_inputs(
            (DataRef("experimental_perturbation_response", "alias://measured-response"),),
            reader=reader,
        )
    assert seen == []


def test_predict_rejects_response_filename_marker() -> None:
    with pytest.raises(LeakageError, match="experimental response"):
        screen_inference_inputs(
            (DataRef("frozen_model_weights", "weights/experimental_response.h5ad"),)
        )


def test_predict_module_does_not_import_train(repo_root: Path) -> None:
    source = (repo_root / "src/vcc26/pipeline/predict.py").read_text(encoding="utf-8")
    tree = ast.parse(source)
    for node in ast.walk(tree):
        imported = isinstance(node, ast.ImportFrom) and node.module is not None
        if imported and node.module.split(".")[-1] == "train":
            pytest.fail(f"predict.py imports {node.module}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[-1] != "train"
    sys.modules.pop("vcc26.pipeline.train", None)
    sys.modules.pop("vcc26.pipeline.predict", None)
    import vcc26.pipeline.predict  # noqa: F401

    assert "vcc26.pipeline.train" not in sys.modules


def test_train_may_name_a_response_file_without_opening_it(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    repo_root: Path,
) -> None:
    response = tmp_path / "experimental_response.h5ad"
    response.write_bytes(b"do-not-read")
    opened: list[str] = []
    real_open = open

    def spy(file: object, *args: object, **kwargs: object) -> object:
        opened.append(str(file))
        return real_open(file, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr("builtins.open", spy)
    code = run_train(
        response=str(response),
        permissions=repo_root / "configs/compliance/permissions.yaml",
    )
    assert code == 0
    assert TRAIN_PROCESS == "train"
    assert str(response) not in opened
    assert response.read_bytes() == b"do-not-read"


def test_predict_cli_refuses_response_path(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    repo_root: Path,
) -> None:
    response = tmp_path / "perturbation_response.h5ad"
    response.write_bytes(b"measured")
    opened: list[str] = []
    real_open = open

    def spy(file: object, *args: object, **kwargs: object) -> object:
        opened.append(str(file))
        return real_open(file, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr("builtins.open", spy)
    permissions = repo_root / "configs/compliance/permissions.yaml"
    with pytest.raises(LeakageError):
        run_predict(response=str(response), permissions=permissions)
    assert predict_main(["--response", str(response), "--permissions", str(permissions)]) == 2
    assert str(response) not in opened
    assert response.read_bytes() == b"measured"
