# Shared guards for the RunPod scripts. Sourced by the other scripts.
# These helpers do not start a process that stays running.

die() {
  echo "error: $*" >&2
  exit 1
}

require_linux_worker() {
  if [[ "$(uname -s)" != "Linux" ]]; then
    die "this command runs on the RunPod Linux worker. On a Mac, pass --dry-run or --local."
  fi
}

persistent_root_path() {
  printf '%s\n' "${VCC_PERSISTENT_ROOT:-/workspace}"
}

require_distinct_persistent_mount() {
  local root source_root source_volume
  root="$(persistent_root_path)"
  if [[ ! -d "$root" ]]; then
    die "persistent root is not a directory. Mount a network volume and set VCC_PERSISTENT_ROOT."
  fi
  source_root="$(df -P / | awk 'NR==2 { print $1 }')"
  source_volume="$(df -P "$root" | awk 'NR==2 { print $1 }')"
  if [[ "$source_root" == "$source_volume" ]]; then
    die "persistent root is on the container disk. Mount a network volume at /workspace."
  fi
  printf '%s\n' "$root"
}

pod_thread_count() {
  local quota period
  if [[ -r /sys/fs/cgroup/cpu.max ]]; then
    read -r quota period < /sys/fs/cgroup/cpu.max
    if [[ "$quota" != "max" && "$period" =~ ^[0-9]+$ && "$period" -gt 0 && "$quota" =~ ^[0-9]+$ ]]; then
      echo $(( (quota + period - 1) / period ))
      return
    fi
  fi
  nproc 2>/dev/null || echo 8
}

require_volume_kind() {
  case "${VCC_VOLUME_KIND:-}" in
    network)
      ;;
    pod)
      echo "warning: a pod volume survives Stop on this pod and does not follow a replacement GPU." >&2
      echo "warning: checkpoints on a pod volume can be stranded. Prefer a network volume." >&2
      ;;
    "")
      die "set VCC_VOLUME_KIND=network after the RunPod UI shows a portable network volume."
      ;;
    *)
      die "VCC_VOLUME_KIND must be network or pod."
      ;;
  esac
}
