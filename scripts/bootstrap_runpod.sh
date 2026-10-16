#!/usr/bin/env bash
# One-shot RunPod bootstrap. Installs the toolchain, syncs the locked environment,
# and exits. It does not create a pod, start an interactive server, download
# training data, or read a submission token.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=lib/common.sh
source "$ROOT/scripts/lib/common.sh"

WITH_CUDA=0
DRY_RUN=0

usage() {
  echo "usage: scripts/bootstrap_runpod.sh [--dry-run] [--with-cuda]"
  echo "default: uv sync from the lockfile, then one health check, then exit"
  echo "--with-cuda: optional Linux CUDA group in requirements/cuda.txt"
}

for arg in "$@"; do
  case "$arg" in
    --dry-run) DRY_RUN=1 ;;
    --with-cuda) WITH_CUDA=1 ;;
    -h|--help) usage; exit 0 ;;
    *) die "unknown argument: $arg" ;;
  esac
done

if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "dry-run: uv python install 3.12"
  echo "dry-run: uv sync --frozen"
  echo "dry-run: uv tool install vcc-cli"
  if [[ "$WITH_CUDA" -eq 1 ]]; then
    echo "dry-run: optional cuda group from requirements/cuda.txt"
  else
    echo "dry-run: cuda group skipped"
  fi
  echo "dry-run: one health check, then exit"
  echo "dry-run: no pod, no payment, no dataset download, no training"
  exit 0
fi

require_linux_worker
require_volume_kind
PERSIST_ROOT="$(require_distinct_persistent_mount)"
cd "$ROOT"

if ! command -v uv >/dev/null 2>&1; then
  curl -LsSf https://astral.sh/uv/install.sh | sh
  # shellcheck disable=SC1091
  if [[ -f "${HOME}/.local/bin/env" ]]; then
    set +u
    # The uv installer writes this file. It is not a secret store.
    source "${HOME}/.local/bin/env"
    set -u
  fi
  export PATH="${HOME}/.local/bin:${PATH}"
fi

uv python install 3.12
uv sync --frozen

if [[ "$WITH_CUDA" -eq 1 ]]; then
  if ! command -v nvidia-smi >/dev/null 2>&1; then
    die "refusing the cuda group without nvidia-smi"
  fi
  cuda_line="$(nvidia-smi | awk '/CUDA Version/ { print $NF }' | head -n 1)"
  case "$cuda_line" in
    12.8*) index_url="https://download.pytorch.org/whl/cu128" ;;
    12.9*) index_url="https://download.pytorch.org/whl/cu129" ;;
    13.*) index_url="https://download.pytorch.org/whl/cu130" ;;
    *) die "no pinned CUDA wheel index for driver CUDA ${cuda_line}" ;;
  esac
  uv pip install --python "$ROOT/.venv/bin/python" \
    --index-url "$index_url" \
    --extra-index-url "https://pypi.org/simple" \
    torch==2.14.1
else
  echo "cuda group skipped"
fi

uv tool install vcc-cli
export PATH="${HOME}/.local/bin:${PATH}"
if [[ -x "${HOME}/.local/bin/vcc" && -d /usr/local/bin ]]; then
  ln -sfn "${HOME}/.local/bin/vcc" /usr/local/bin/vcc
fi

mkdir -p \
  "${PERSIST_ROOT}/vcc-data" \
  "${PERSIST_ROOT}/checkpoints" \
  "${PERSIST_ROOT}/predictions" \
  "${PERSIST_ROOT}/logs"

threads="$(pod_thread_count)"
cat > "${PERSIST_ROOT}/vcc-worker.env" <<EOF
VCC_PERSISTENT_ROOT=${PERSIST_ROOT}
VCC_DATA_ROOT=${PERSIST_ROOT}/vcc-data
VCC_CHECKPOINT_DIR=${PERSIST_ROOT}/checkpoints
VCC_VOLUME_KIND=${VCC_VOLUME_KIND}
OPENBLAS_NUM_THREADS=${threads}
OMP_NUM_THREADS=${threads}
EOF

export VCC_PERSISTENT_ROOT="${PERSIST_ROOT}"
bash "$ROOT/scripts/remote_health.sh" --worker --persistent-root "${PERSIST_ROOT}"
echo "bootstrap finished; no server left running"
exit 0
