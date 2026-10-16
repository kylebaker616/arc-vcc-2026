from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest
import yaml

from vcc26.cli import main
from vcc26.environment import fingerprint


def test_torch_is_not_installed_or_declared(repo_root: Path) -> None:
    project = (repo_root / "pyproject.toml").read_text(encoding="utf-8")
    assert "torch" not in project.lower()
    assert importlib.util.find_spec("torch") is None


def test_local_and_runpod_runtime_caps(repo_root: Path) -> None:
    with (repo_root / "configs/runtime/local.yaml").open(encoding="utf-8") as handle:
        local = yaml.safe_load(handle)
    with (repo_root / "configs/runtime/runpod.yaml").open(encoding="utf-8") as handle:
        remote = yaml.safe_load(handle)
    assert local["host"] == "apple_silicon_m1"
    assert local["ram_gb"] == 8
    assert local["arch"] == "arm64"
    assert local["python"] == "3.12"
    assert local["thread_caps"] == {
        "OPENBLAS_NUM_THREADS": "2",
        "OMP_NUM_THREADS": "2",
        "MALLOC_ARENA_MAX": "2",
    }
    assert local["forbid_full_matrix_densify"] is True
    assert remote["host_ram_gb_min"] >= 64
    assert remote["provision_without_human_approval"] is False
    assert remote["submit_without_human_approval"] is False
    assert remote["spot"] is False


def test_gitignore_excludes_secrets_and_large_artifacts(repo_root: Path) -> None:
    text = (repo_root / ".gitignore").read_text(encoding="utf-8")
    for pattern in ("*.h5ad", "*.vcc", "*.zip", ".env", ".venv/", "checkpoints/"):
        assert pattern in text


def test_source_has_no_hardcoded_home_path(repo_root: Path) -> None:
    for path in (repo_root / "src").rglob("*.py"):
        text = path.read_text(encoding="utf-8")
        assert "/Users/" not in text
        assert "kylebaker" not in text


def test_cli_check_permissions_and_fingerprint(
    repo_root: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(repo_root)
    assert main(["check-permissions"]) == 0
    assert main(["predict"]) == 0
    assert main(["predict", "--response", "experimental_response.h5ad"]) == 2
    identity = fingerprint()
    assert {"python", "os", "arch", "platform"} <= set(identity)
