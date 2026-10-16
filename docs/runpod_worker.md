# RunPod worker

C03 prepares the worker from this repository. It does not create a pod, attach a card, or store a token. The owner compares `reports/steps/C03.json` with the live RunPod UI, then creates the pod and the network volume there.

## What to rent

Prefer one Community Cloud RTX 3090 (24 GB) at the published $0.22/hour when the listing shows at least 64 GB host RAM and 8 vCPUs. Host RAM and vCPUs are included in that hourly price. Reject a cheaper or faster card whose host RAM is under 64 GB. If no 3090 meets that RAM floor, the fallback is a Community RTX 4090 at the published $0.34/hour with the same RAM and vCPU floor. Leave spot and preemptible off. Published rates are in `configs/runtime/runpod_price_card.yaml`. They are not a checkout quote.

Storage on the proposal:

- 200 GB network volume, standard tier, published $0.07/GB/month ($14.00/month). This is where training data and checkpoints go.
- 30 GB container disk for the image and the virtualenv. Published $0.10/GB/month while the pod is running.
- 0 GB pod volume.

The projected C03 session is one GPU hour plus 14 days of the 200 GB network volume: $6.67. Keeping that volume for a full 730-hour month, plus the same GPU hour, is $14.22. A later 20-hour gate envelope is $10.93 and is not authorized by C03. Leaving the pod running for 24 hours is listed on the bill so an idle session stays visible.

## Three disks

| disk | survives Stop | survives a new pod | billing after Stop | use |
|---|---|---|---|---|
| Container disk | no | no | no, the pod is gone | operating system and `.venv` only |
| Pod volume | yes, on that same pod | no; a replacement GPU does not receive it | yes, and the idle rate is higher ($0.20/GB/month published) | avoid for the corpus |
| Network volume | yes | yes, for a new pod in the same datacenter | yes, until the volume is deleted ($0.07/GB/month under 1 TB) | `/workspace` data, checkpoints, logs |

`/workspace` is the mount. A directory created on `/` is container disk even if it is named `workspace`. The bootstrap refuses a persistent root whose filesystem is the same device as `/`. Set `VCC_VOLUME_KIND=network` when the RunPod UI says the attached disk is a network volume. `VCC_VOLUME_KIND=pod` is accepted only as a degraded warning: the health check does not call that disk portable.

On a RunPod network volume the guest `df` for `/workspace` reports the shared MooseFS cluster, not the purchased quota. The quota is the size shown for that volume in the RunPod UI. Host `/proc/meminfo` and `nproc` likewise show the machine, not the pod. The pod allocation is the cgroup memory max and cpu quota (`RUNPOD_MEM_GB` and `RUNPOD_CPU_COUNT` match those limits). C03 records those cgroup numbers. It does not read a checkout rate from inside the guest.

## Bootstrap

After the pod is up and the network volume is mounted at `/workspace`, copy the repo with `scripts/sync_code.sh` and run:

```bash
export VCC_VOLUME_KIND=network
export VCC_PERSISTENT_ROOT=/workspace
bash scripts/bootstrap_runpod.sh
```

That installs uv and Python 3.12, runs `uv sync --frozen`, installs the `vcc` CLI, links it to `/usr/local/bin/vcc`, creates `/workspace/vcc-data`, `/workspace/checkpoints`, `/workspace/predictions`, and `/workspace/logs`, runs one health check, and exits. Thread caps in `vcc-worker.env` follow the cgroup CPU quota, not the host `nproc`. It does not start a notebook or any other process that stays up. The pod image may already be listening with its own proxy; these scripts do not launch that. Training does not need a token. Leave `VCC_TOKEN` unset. A later submit step, after a person approves it, can pass a token from the environment into `vcc login --token-stdin`. The bootstrap does not write that variable into `vcc-worker.env`.

The CUDA group is `requirements/cuda.txt` (`torch==2.14.1`). Default bootstrap skips it. `bash scripts/bootstrap_runpod.sh --with-cuda` installs it on Linux only, after `nvidia-smi` reports CUDA 12.8, 12.9, or 13. C03 does not use that flag. `uv sync` on the Mac does not install it.

## Health and watchdog

```bash
bash scripts/remote_health.sh --worker --persistent-root /workspace
bash scripts/watchdog.sh
```

Health records GPU memory, RAM, disk free, open-file limits, CPU count, CUDA availability, git SHA, and installed versions. On the worker it runs `uv run pytest -q` and `vcc --help` once and writes `reports/steps/remote_health.json`. The watchdog is the same capacity snapshot with elapsed time. Both commands exit.

On the Mac, before a pod exists:

```bash
bash scripts/bootstrap_runpod.sh --dry-run
bash scripts/remote_health.sh --local --skip-pytest
uv run vcc26 runpod-preflight --out reports/steps/C03.json
```

`remote_health.sh --local` writes `reports/steps/local_preflight.json`. That file is a workstation snapshot. It does not mean a RunPod worker ran.

On the worker, after bootstrap has written `reports/steps/remote_health.json` and the owner has already created the pod:

```bash
uv run vcc26 runpod-preflight \
  --remote-health reports/steps/remote_health.json \
  --owner-approved \
  --out reports/steps/C03.json
```

`--owner-approved` records that approval. It does not create a pod or send a payment.

## Sync

`RUNPOD_SSH` is `user@host`. The script reads `RUNPOD_SSH_PORT` and `RUNPOD_IDENTITY` when those are set. It does not contain a key.

```bash
export RUNPOD_SSH=user@host
bash scripts/sync_code.sh push
bash scripts/sync_code.sh pull-reports
bash scripts/sync_code.sh pull-checkpoint-manifest
```

`push` sends the repository and refuses matrices, archives, checkpoints, `.env`, and key files via `scripts/rsync-excludes.txt`. `pull-reports` brings small reports back. `pull-checkpoint-manifest` brings JSON and CSV only. Weight files stay on the network volume and stay out of Git.

## Stop

1. Confirm checkpoints are on the network mount, not the container disk: `df -P "$VCC_PERSISTENT_ROOT"` and `df -P "$VCC_CHECKPOINT_DIR"`. The device must differ from `df -P /`.
2. Pull reports: `bash scripts/sync_code.sh pull-reports`.
3. In the RunPod UI, choose Stop. That ends GPU billing. Terminate deletes the pod and its pod volume. The network volume remains and keeps billing until you delete the volume itself.
4. Do not leave the pod running after the script exits. Nothing in these scripts waits, restarts, or opens a server.
