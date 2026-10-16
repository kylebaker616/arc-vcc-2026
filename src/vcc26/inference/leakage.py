"""Show that inference source cannot import training labels."""

from __future__ import annotations

import ast
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

_HOME_PATH = re.compile(r"(?:/Users|/home)/[^\s\"']+")

BANNED_MODULES = ("vcc26.train_labels", "vcc26.model.mock_fit")
_PACKAGE_ROOT = Path(__file__).resolve().parents[1]
_SRC_ROOT = _PACKAGE_ROOT.parent


def static_inference_graph() -> dict[str, Any]:
    start = [
        *sorted((_PACKAGE_ROOT / "inference").glob("*.py")),
        _PACKAGE_ROOT / "io" / "csr_writer.py",
        _PACKAGE_ROOT / "pipeline" / "predict.py",
    ]
    seen: set[Path] = set()
    violations: list[str] = []
    queue = [path for path in start if path.is_file()]
    while queue:
        path = queue.pop()
        if path in seen:
            continue
        seen.add(path)
        for module in _imported_modules(path):
            if module == BANNED_MODULES[0] or module.startswith(BANNED_MODULES[0] + "."):
                violations.append(f"{path.name} imports {module}")
            if module == BANNED_MODULES[1]:
                violations.append(f"{path.name} imports {module}")
            resolved = _module_path(module)
            if resolved is not None and resolved not in seen:
                queue.append(resolved)
    names = sorted(path.relative_to(_PACKAGE_ROOT).as_posix() for path in seen)
    return {
        "passed": not violations,
        "modules_reached": names,
        "violations": violations,
        "banned_modules": list(BANNED_MODULES),
    }


def fresh_interpreter_proof() -> dict[str, Any]:
    """Import the inference stage in a new interpreter and list banned modules."""

    script = (
        "import sys\n"
        "import vcc26.inference.stage\n"
        "banned = [\n"
        "    name for name in sys.modules\n"
        "    if name == 'vcc26.train_labels'\n"
        "    or name.startswith('vcc26.train_labels.')\n"
        "    or name == 'vcc26.model.mock_fit'\n"
        "]\n"
        "print('\\n'.join(banned))\n"
        "raise SystemExit(0 if not banned else 3)\n"
    )
    env = os.environ.copy()
    env["PYTHONPATH"] = str(_SRC_ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    env.setdefault("OPENBLAS_NUM_THREADS", "2")
    env.setdefault("OMP_NUM_THREADS", "2")
    proc = subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True,
        text=True,
        env=env,
        timeout=60,
        check=False,
    )
    loaded = [line for line in proc.stdout.splitlines() if line.strip()]
    passed = proc.returncode == 0 and not loaded
    result: dict[str, Any] = {
        "exit_code": proc.returncode,
        "banned_modules_loaded": loaded,
        "passed": passed,
    }
    if not passed:
        result["stderr_tail"] = _HOME_PATH.sub("${HOME}/…", proc.stderr[-400:])
    return result


def _imported_modules(path: Path) -> list[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    modules: list[str] = []
    package = _package_name(path)
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            modules.extend(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                base = package
                for _ in range(node.level - 1):
                    base = base.rpartition(".")[0]
                if node.module:
                    modules.append(f"{base}.{node.module}")
                else:
                    modules.extend(
                        f"{base}.{alias.name}" if base else alias.name for alias in node.names
                    )
            elif node.module:
                modules.append(node.module)
    return modules


def _package_name(path: Path) -> str:
    relative = path.relative_to(_PACKAGE_ROOT).with_suffix("")
    parts = list(relative.parts)
    if parts[-1] == "__init__":
        parts = parts[:-1]
    return ".".join(("vcc26", *parts[:-1])) if parts[:-1] else "vcc26"


def _module_path(module: str) -> Path | None:
    if not module.startswith("vcc26."):
        return None
    relative = Path(*module.split(".")[1:])
    file_path = _PACKAGE_ROOT / relative.with_suffix(".py")
    package_init = _PACKAGE_ROOT / relative / "__init__.py"
    if file_path.is_file():
        return file_path
    if package_init.is_file():
        return package_init
    return None
