#!/usr/bin/env bash
# Print one watchdog snapshot as JSON and exit.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
exec uv run python -m vcc26.runtime.watchdog
