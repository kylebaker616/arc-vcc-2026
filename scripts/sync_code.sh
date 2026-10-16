#!/usr/bin/env bash
# Sync code and small artifacts over SSH. Training data and checkpoints stay put.
# Requires RUNPOD_SSH for a real transfer. --dry-run opens no connection.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=lib/common.sh
source "$ROOT/scripts/lib/common.sh"

DRY_RUN=0
MODE=""

usage() {
  echo "usage: scripts/sync_code.sh [--dry-run] push | pull-reports | pull-checkpoint-manifest"
  echo "env: RUNPOD_SSH=user@host  RUNPOD_REPO=/workspace/vcc-implementation"
  echo "optional: RUNPOD_SSH_PORT  RUNPOD_IDENTITY"
}

for arg in "$@"; do
  case "$arg" in
    --dry-run) DRY_RUN=1 ;;
    push|pull-reports|pull-checkpoint-manifest) MODE="$arg" ;;
    -h|--help) usage; exit 0 ;;
    *) die "unknown argument: $arg" ;;
  esac
done

if [[ -z "$MODE" ]]; then
  usage
  die "choose push, pull-reports, or pull-checkpoint-manifest"
fi

EXCLUDE="$ROOT/scripts/rsync-excludes.txt"
REMOTE_REPO="${RUNPOD_REPO:-/workspace/vcc-implementation}"

if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "dry-run: mode ${MODE}"
  echo "dry-run: exclude file scripts/rsync-excludes.txt"
  echo "dry-run: destination repo path is the remote workspace checkout"
  echo "dry-run: no connection opened"
  echo "dry-run: checkpoints and training matrices are excluded"
  exit 0
fi

if [[ -z "${RUNPOD_SSH:-}" ]]; then
  die "set RUNPOD_SSH to user@host. This script does not create a pod."
fi
command -v rsync >/dev/null 2>&1 || die "rsync is not installed"

ssh_cmd=(ssh)
if [[ -n "${RUNPOD_SSH_PORT:-}" ]]; then
  ssh_cmd+=(-p "$RUNPOD_SSH_PORT")
fi
if [[ -n "${RUNPOD_IDENTITY:-}" ]]; then
  ssh_cmd+=(-i "$RUNPOD_IDENTITY")
fi

case "$MODE" in
  push)
    rsync -a --partial --exclude-from "$EXCLUDE" -e "${ssh_cmd[*]}" \
      "$ROOT/" "${RUNPOD_SSH}:${REMOTE_REPO}/"
    ;;
  pull-reports)
    mkdir -p "$ROOT/reports"
    rsync -a --partial --exclude-from "$EXCLUDE" -e "${ssh_cmd[*]}" \
      "${RUNPOD_SSH}:${REMOTE_REPO}/reports/" "$ROOT/reports/"
    ;;
  pull-checkpoint-manifest)
    mkdir -p "$ROOT/reports/checkpoints"
    rsync -a --partial \
      --include='*/' --include='*.json' --include='*.csv' --exclude='*' \
      -e "${ssh_cmd[*]}" \
      "${RUNPOD_SSH}:${REMOTE_REPO}/checkpoints/" "$ROOT/reports/checkpoints/"
    ;;
esac
exit 0
