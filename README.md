# vcc26

Permission-agnostic code for the ARC Virtual Cell Challenge 2026. This repository starts from the v2.2 roadmap: learned weights at inference, fresh counts, and no PIE checkpoint until a written authorization artifact says otherwise.

The scientific constraints live in `docs/ARC_VCC_2026_Winning_Engineering_Roadmap (2).md`. Gate 01 steps live in `docs/ARC_VCC_2026_Cursor_Frontier_Gate01_Runbook.md`.

## Workstation

Local development targets an Apple Silicon M1 with 8 GB of RAM, Python 3.12, and `uv`. PyTorch, CUDA wheels, and pretrained checkpoints are not dependencies of this environment. Full 360,000-cell generation belongs on a RunPod worker with at least 64 GB of host RAM, after a person provisions it.

## Commands

From this directory:

```bash
uv sync
uv run pytest
uv run ruff check .
```

Permission and environment checks:

```bash
uv run vcc26 check-permissions
uv run vcc26 fingerprint
uv run python -m vcc26.pipeline.train
uv run python -m vcc26.pipeline.predict
```

Inspect an already downloaded control bundle. `VCC_DATA_ROOT` is the directory that contains `manifest.json`, `gene_names.csv`, `pert_counts.csv`, and `context_<label>.h5ad`. The command stores aliases, not that directory:

```bash
uv run vcc26 inspect-controls \
  --bundle "$VCC_DATA_ROOT" \
  --out reports/controls_A_B_C.json \
  --manifest-out data/manifests/validation.json \
  --cache data/cache/validation_control_stats.json
```

The inspector opens each H5AD with AnnData `backed='r'`, samples CSR rows, and streams count chunks. It does not densify a matrix. Final D/E/F controls are a different bundle (`VCC_DATA_ROOT_FINAL`) and are not downloaded before 2026-10-22.

Assay-control audit (C01A). This writes measured depth, sparsity, gene-axis, and guide summaries. It leaves roadmap claims such as the 20,000 UMI target median in a separate reported-metadata block. It does not replace `inspect-controls`:

```bash
uv run vcc26 assay-controls \
  --bundle "$VCC_DATA_ROOT" \
  --json-out reports/assay/controls_summary.json \
  --csv-out reports/assay/controls_summary.csv \
  --step-out reports/steps/C01A.json
```

`train` and `predict` are separate entry points. In the C00 boundary they do not fit a model. `predict` refuses an experimental perturbation-response path and writes no cells.

Tiny engineering fixture (C02). This is an automated test, not a submission. It fits a mock ridge on synthetic labels, writes coefficients, and decodes 40 cells. It does not build the 360,000-cell official matrix:

```bash
uv run vcc26 smoke \
  --fixture tiny \
  --out artifacts/fixtures/tiny \
  --health-out reports/fixtures/tiny_health.json \
  --seed 0
uv run vcc26 validate-contract \
  --manifest data/manifests/validation.json \
  --bundle "$VCC_DATA_ROOT" \
  --out reports/fixtures/contract_validation.json
```

`validate-contract` reads the gene and target panel and stats the control files. It does not open the H5AD matrices. A full `vcc sample` is generated only when the memory guard allows it; on the 8 GB profile it is refused and is never described as a trained model.

## Local workflow

1. Keep official controls, H5AD files, `.vcc` archives, tokens, and checkpoints outside Git. Point `VCC_DATA_ROOT` at that directory when a later step needs it. This package does not assume a home-directory path.
2. Cap BLAS threads before any numerical work: `OPENBLAS_NUM_THREADS=2`, `OMP_NUM_THREADS=2`, `MALLOC_ARENA_MAX=2`. The same caps are in `configs/runtime/local.yaml`.
3. Read challenge-scale H5AD files in backed or chunked mode. A full dense conversion of the prediction matrix is out of scope for this machine.
4. Context ids come from the phase manifest, in the order that file lists them.

## RunPod workflow

`configs/runtime/runpod.yaml` is the worker profile: at least 64 GB host RAM, 8 vCPUs, a 24 GB RTX 3090 when that listing has the RAM, and a 200 GB network volume mounted at `/workspace`. Spot stays off. The published price card and the projected session cost are in `configs/runtime/runpod_price_card.yaml` and `docs/runpod_worker.md`. Provisioning and payment stay in the RunPod UI.

Local checks, with no pod created:

```bash
bash scripts/bootstrap_runpod.sh --dry-run
uv run vcc26 runpod-preflight --out reports/steps/C03.json
```

After the owner has created the pod and the network volume:

```bash
export RUNPOD_SSH=user@host
bash scripts/sync_code.sh push
# on the worker:
export VCC_VOLUME_KIND=network
export VCC_PERSISTENT_ROOT=/workspace
bash scripts/bootstrap_runpod.sh
uv run vcc26 runpod-preflight \
  --remote-health reports/steps/remote_health.json \
  --owner-approved \
  --out reports/steps/C03.json
```

`uv sync` does not install PyTorch. `requirements/cuda.txt` is the optional CUDA group, used only with `bash scripts/bootstrap_runpod.sh --with-cuda` on Linux. Training data and checkpoints stay on the network volume. `scripts/sync_code.sh` copies code and small reports, not matrices or secrets. Stop the pod from the RunPod UI after pulling reports. The network volume keeps billing until it is deleted. A pod volume does not follow a replacement GPU.

`vcc submit` still waits for a separate human decision. The bootstrap does not read a token.

Public CRISPRi tables and whole-context folds (C04). Files larger than 10 GB are refused unless a person confirms them. The command writes compact tables under `data/processed/c04/` and the coverage reports under `reports/`. It does not train.

C04B audits the K562 genome-wide day-8 pseudobulk without rewriting those tables. It expects `K562_gwps_raw_bulk_01.h5ad` under `data/raw/replogle/` and the official panel under `$VCC_DATA_ROOT`:

```bash
uv run python scripts/c04b_gwps_qc.py
```

C05 fits the essential-only W1 checkpoint on the frozen K562 and RPE1 tables. It scores Jiang A549 as a Mixscale proxy and does not open the sealed Jiang contexts. The checkpoint stays under `checkpoints/`, which Git ignores.

C06 reads that frozen checkpoint and samples nonnegative integer counts from context NTC compositions and empirical library sizes. It does not refit W1. Genes outside the shared response axis stay missing rather than being filled with a zero log2 fold-change. The official 360,000-cell file is written only when `manifest.json` and `context_A/B/C.h5ad` are present and match the C01 hashes. `vcc submit` is not called.

```bash
uv run vcc26 decode-c06 \
  --checkpoint checkpoints/c05/w1_dev_whole_context.npz \
  --bundle "${VCC_DATA_ROOT:-/workspace/vcc-data}" \
  --processed-dir data/processed/c04 \
  --out-dir predictions/c06 \
  --step-out reports/steps/C06.json
```

```bash
uv run vcc26 train-c05 \
  --processed-dir data/processed/c04 \
  --checkpoint-dir checkpoints/c05 \
  --report-dir reports \
  --gwps data/raw/replogle/K562_gwps_raw_bulk_01.h5ad \
  --panel "${VCC_DATA_ROOT:-/workspace/vcc-data}/pert_counts.csv" \
  --step-out reports/steps/C05.json
```

```bash
uv run vcc26 build-c04 \
  --replogle-k562 data/raw/replogle/K562_essential_raw_bulk_01.h5ad \
  --replogle-rpe1 data/raw/replogle/rpe1_raw_bulk_01.h5ad \
  --jiang-de data/raw/jiang/DE_results_all_pathway.zip \
  --h1-zip data/raw/h1/vcc2026-h1-benchmark-v0.2.0.zip \
  --processed-dir data/processed/c04 \
  --report-dir reports \
  --family-path data/raw/hgnc_complete_set.txt \
  --step-out reports/steps/C04.json
```

## Compliance

`configs/compliance/permissions.yaml` is the conservative default:

- `retrieval_mode: weights_only`
- `pie_enabled: false`
- `decoder_mode: distribution_faithful`
- `ntc_mode: fit_and_sample`
- experimental perturbation-response files stay out of inference
- literal NTC row copying stays off

`check_permissions()` rejects `pie_enabled: true`, `retrieval_mode: trained_memory`, and literal NTC copying unless that flag is on an explicit allowlist and an authorization artifact names it. Setting `require_written_permission_for_optional: false` does not disable the gate.

## Layout

- `src/vcc26/contracts.py` — `PredictionRequest`, `ResponsePrediction`, `TrainingArtifactManifest`
- `src/vcc26/io/challenge_contract.py` — 18,533 genes, 300 × 3 × 400 cells, CSR raw counts
- `src/vcc26/io/controls.py` — backed control inspection, source manifest, compact stats cache
- `src/vcc26/io/assay.py` — C01A measured NTC depth, sparsity, gene order, and guide strata
- `src/vcc26/fixture/` — tiny engineering fixture, not an official submission
- `src/vcc26/data/` — public CRISPRi tables, CPM log fold changes, and whole-context folds
- `src/vcc26/inference/` — coefficient-only prediction, multinomial decoder, memory guard
- `src/vcc26/io/csr_writer.py` — CSR shards combined without a dense matrix
- `src/vcc26/io/phase.py` — validation A/B/C versus final D/E/F, without downloading final controls
- `src/vcc26/compliance/permissions.py` — fail-closed flags
- `src/vcc26/pipeline/train.py` and `src/vcc26/pipeline/predict.py` — separate processes
- `docs/` — provenance, licenses, organizer questions, decisions, threat model
- `reports/` — step reports, experiments, controls, and the Gate 01 packet

## Official prediction contract

An official submission is 300 targets, 3 contexts, and 400 cells: 360,000 predicted cells on 18,533 genes. Counts are finite, nonnegative integers in a CSR matrix with stored zeros removed. Control rows are omitted. Gene order follows the official gene list. Context order follows the phase manifest.
