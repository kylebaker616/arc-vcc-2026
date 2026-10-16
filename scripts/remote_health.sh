#!/usr/bin/env bash
# One health check, then exit. GPU, RAM, disk, file limits, CPU, CUDA, git, versions.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=lib/common.sh
source "$ROOT/scripts/lib/common.sh"

WORKER=0
LOCAL=0
SKIP_PYTEST=0
PERSIST=""

usage() {
  echo "usage: scripts/remote_health.sh --worker | --local [--skip-pytest]"
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --worker) WORKER=1; shift ;;
    --local) LOCAL=1; shift ;;
    --skip-pytest) SKIP_PYTEST=1; shift ;;
    --persistent-root)
      [[ $# -ge 2 ]] || die "missing path after --persistent-root"
      PERSIST="$2"
      shift 2
      ;;
    --persistent-root=*)
      PERSIST="${1#--persistent-root=}"
      shift
      ;;
    -h|--help) usage; exit 0 ;;
    *) die "unknown argument: $1" ;;
  esac
done

if [[ "$WORKER" -eq 1 && "$LOCAL" -eq 1 ]]; then
  die "pass only one of --worker and --local"
fi
if [[ "$WORKER" -eq 0 && "$LOCAL" -eq 0 ]]; then
  die "pass --worker on RunPod or --local for a Mac preflight"
fi

cd "$ROOT"
if [[ "$WORKER" -eq 1 ]]; then
  require_linux_worker
  require_volume_kind
  if [[ -z "$PERSIST" ]]; then
    PERSIST="$(require_distinct_persistent_mount)"
  fi
  out="reports/steps/remote_health.json"
  args=(uv run python -m vcc26.runtime.health --out "$out" --worker --persistent-root "$PERSIST")
else
  out="reports/steps/local_preflight.json"
  args=(uv run python -m vcc26.runtime.health --out "$out" --local)
fi
if [[ "$SKIP_PYTEST" -eq 1 ]]; then
  args+=(--skip-pytest)
fi

"${args[@]}"
exit 0
