# Decision log

Append-only. New entries go at the top. An entry records the decision, the evidence that was actually in hand, and what would reverse it.

## 2026-10-15 — C03 RunPod bill, no pod

**Decision.** Prepare the Linux bootstrap, health check, and code sync on the Mac. Do not create a RunPod pod, attach a card, or send a credential. The preferred listing is a non-spot Community RTX 3090 at the published $0.22/hour only when the live UI shows at least 64 GB host RAM and 8 vCPUs, plus a 200 GB standard network volume. Host RAM and vCPUs are included in the GPU hour. A 4090 at $0.34/hour is the fallback when no 3090 has the RAM. Training data and checkpoints belong on the network volume mounted at `/workspace`. The container disk and a pod volume are not that store.

**Evidence.** The RunPod pricing page, marked updated October 8, 2026, and read October 15, 2026, lists RTX 3090 Community $0.22/hour and Secure $0.50/hour, RTX 4090 Community $0.34/hour and Secure $0.89/hour, network storage standard $0.07/GB/month under 1 TB, container disk $0.10/GB/month while running, and pod-volume idle $0.20/GB/month. Using a 730-hour month, one GPU hour plus 14 days of 200 GB network storage rounds to $6.67. A full month of that volume plus the same GPU hour rounds to $14.22. A 20-hour later envelope rounds to $10.93 and is not authorized. These are list prices, not the checkout quote. No remote health check has run. Owner approval is pending. GPU-hours spent by this step: 0. Cost charged by this step: $0.00.

**Consequence.** `scripts/bootstrap_runpod.sh` syncs the locked environment, installs `vcc`, and exits. The CUDA group in `requirements/cuda.txt` stays off unless `--with-cuda` is passed on Linux. `scripts/sync_code.sh` refuses matrices, checkpoints, and secrets. `scripts/remote_health.sh` and `scripts/watchdog.sh` print one snapshot and exit. C04 does not start until the owner provisions the pod and `reports/steps/remote_health.json` records a network volume.

**Reversal.** A live UI price that differs from the card replaces the projection before anyone deploys. A listing under 64 GB host RAM is not accepted at the $0.22 rate. Spot stays off until a checkpoint restart has been shown.

**Next.** The owner approves the live RunPod price and creates the pod plus the 200 GB network volume in the UI. Then run `scripts/bootstrap_runpod.sh` on that worker.

## 2026-10-15 — C02 tiny fixture, no official-sized allocation

**Decision.** Exercise the mock predictor, fresh count decoder, and CSR shard writer on a 40-cell engineering fixture. Do not construct the official 360,000-cell matrix on this 8 GB machine, and do not run `vcc sample --full`. The fixture is not a trained submission and has no competition score.

**Evidence.** `vcc26 smoke --fixture tiny --seed 0` passed and reproduced. The second run wrote the same shard sha256 `c95fbfdd88a8e09c70386e2d7f34d4689d8adf0324fae9f3927ac1e6ab1eb769`. Shape was 40 cells by 40 genes, nnz 1,129, density 0.705625, total counts 21,967, stored zeros 0, int32. Context order was CTX_B then CTX_A. Depth min/median/max were 410 / 524 / 801. The minimum correlation between decoded composition and the control-relative mean was 0.99566817. Copied control rows: 0. Ridge coefficients vary by context (max abs delta 0.56407730) and by target (1.16100325); weights sha256 `04aedb87a0d1723a590955a1d9010d2bd1ff5743ec6810905d69b9a1e6e7b0eb`. A fresh interpreter importing the inference stage did not load `vcc26.train_labels` or `vcc26.model.mock_fit`. Peak RSS 180,060,160 bytes. Wall clock 0.612 s.

At that fixture density the official 360,000 × 18,533 CSR is about 37,665,642,608 bytes and the dense float64 matrix is 53,375,040,000 bytes. Neither was allocated. Measured reclaimable memory was 1,423,130,624 bytes. The conservative `vcc sample --full` peak, four times an 866,880,008-byte payload, is 3,467,520,032 bytes, so the generator was not started. `vcc sample --help` was read only. The sample was not labeled trained or competitive.

`vcc26 validate-contract` passed with 0 issues. It checked 18,533 genes, 300 targets, contexts A, B, C in manifest order, and 400 cells per target (360,000 metadata only). Model cells constructed: 0. The three H5AD files and the zip were not opened; their byte sizes still match C01. Panel sha256 values match C01. `uv run ruff check .` passed and `uv run pytest -q` reported 69 passed.

**Consequence.** Official raw controls stay outside the fixture path. C06 remains the step that builds a real 360,000-cell file, on a machine with enough RAM. A `vcc sample` file, if one is generated later, is an untrained CLI check.

**Reversal.** A host whose measured reclaimable memory clears the sample peak estimate, and whose RAM limit is above 8 GiB, may run `vcc sample --full` as plumbing. That run still cannot be called a model. Changing the official gene or target panel would fail `validate-contract` until C01 is repeated.

**Next.** C03: write the RunPod bootstrap and resource bill. Do not provision a pod or pay for compute.

## 2026-10-14 — C01A assay-control audit of validation NTCs

**Decision.** Keep the reported 20,000 UMI figure and the 80% on-target selection threshold in the roadmap v2.3 metadata block. The decoder's depth input is the measured per-context library-size distribution from the local NTC matrices. Cell-line identity stays withheld. Guide strata are used only where `ntc_id` is present.

**Evidence.** `vcc26 assay-controls` on the extracted validation bundle, AnnData `backed='r'` plus CSR chunks capped at 8 MiB. Status pass, 0 warnings, 11 missing metadata fields. Peak RSS 220,594,176 bytes. Wall clock 10.859 s. Largest chunk read 3,274,736 bytes. File hashes match C01. Official gene order sha256 `e7f9a3f37c34fac61d98d2478eceec0806e2dffd19df49c7b9eb2f258fa42529` (18,533 symbols). Target panel count 300.

Independently measured library-depth medians were A 20,109, B 19,946, and C 20,034 UMIs. The 10% and 90% quantiles were 9,026.9 and 34,328.3 (A), 10,552.7 and 29,600.1 (B), and 9,971.6 and 33,875.3 (C). Cells with depth exactly 20,000: A 0, B 2, C 1, out of 18,400 each. Fraction zero was 0.67768869, 0.70221515, and 0.68266364. Detected-gene medians were 6,147, 5,756, and 6,006. These q25/q50/q75 depth numbers, zero fractions, and detected-gene medians match the C01 CSR scan.

`ntc_id` is present in each context, 46 guides, guessed false. Across-guide median depth CV was 0.03127525, 0.02109956, and 0.03079806, against cell-level library-depth CV of 0.45920955, 0.38524605, and 0.4375097. Genes on the official axis with no positive count in that context: 2,398, 2,853, and 2,317. Genes missing from the axis: 0. Counts are integers stored as float32.

Missing from obs, and left missing: `cell_line`, `celltype`, `tissue`, `disease`, `disease_status`, `donor`, `lineage`, `knockdown_efficiency`, `on_target_reduction`, `guide_efficiency`, `efficacy`. The 80% on-target figure was not measured on these NTC cells.

**Consequence.** C06 samples depth from the empirical per-context distribution in `reports/assay/controls_summary.json`. A constant 20,000 count is not a decoder parameter. `ntc_id` stratification is available and is a small shift next to within-guide depth spread. Unmeasured genes stay masked; never-detected axis genes are a separate count. C01 remains the contract inspection. Absent guide labels would be evidence, not a Gate 01 blocker; here the labels are present.

**Reversal.** A later bundle whose measured depth is actually constant, or whose `ntc_id` column is absent, replaces this distribution for that bundle. A written per-target efficacy table would fill the efficacy gap. Neither change authorizes `vcc submit` or a cloud rental.

**Next.** C02: tiny engineering fixture and CSR writer. Full 360,000-cell generation stays on a later RunPod step.

## 2026-10-14 — C01 backed inspection of validation controls

**Decision.** Inspect the local official validation bundle in AnnData backed mode and CSR chunks. Keep cell matrices outside Git. Record aliases and hashes in `data/manifests/validation.json` and quantiles in `data/cache/validation_control_stats.json`. Do not download final D/E/F controls before 2026-10-22.

**Evidence.** `vcc 0.2.2`, `vcc datasets list` (`controls` / `vcc_2026_controls.zip`), and `vcc prep --help` (`-g` genes, `--perts` for the target CSV, default context column `context`, 18,533 genes, 400 cells). The on-disk manifest partition is `val`, panel `vcc2026-val-1`, contexts A, B, C in that order. Inspection status was pass: 18,400 cells by 18,533 genes in each CSR H5AD, float32 values that are integers, gene symbols aligned with `gene_names.csv` after its `gene_name` header, 300 targets, 46 NTC ids, 0 warnings. Peak RSS was 184,270,848 bytes. The largest CSR chunk read was 3,274,736 bytes. `vcc prep --help` calls `-g` a headerless CSV; the shipped `gene_names.csv` has a header row, so a later `vcc prep` call has to pass the 18,533 symbols without that header.

**Consequence.** Context order and the target panel come from the bundle manifest and `pert_counts.csv`. A final bundle is a different directory and a different target panel. `inspect-controls` refuses a chunk that would exceed 8 MiB before reading it, and it does not densify `X`.

**Reversal.** A real D/E/F bundle supplied locally after 2026-10-22 can be inspected with the same command. That does not authorize `vcc submit` or a cloud rental.

**Next.** C02: a tiny engineering fixture and CSR writer. Do not build 360,000 cells on this machine.

## 2026-10-14 — C00 conservative repository

**Decision.** Initialize the permission-agnostic mainline and stop there. Defaults are `retrieval_mode=weights_only`, `pie_enabled=false`, `decoder_mode=distribution_faithful`, `ntc_mode=fit_and_sample`, and `resource_mode=personal`. Train and inference are separate entry points. Local dependencies exclude PyTorch and CUDA.

**Evidence.** Roadmap v2.2 section 2B and the Gate 01 runbook step C00. No organizer reply is stored in this repository. No model has been fit.

**Consequence.** `check_permissions()` fails closed on PIE, trained response memory, and literal NTC copying unless an explicit allowlist and an authorization artifact both name the flag. Final prediction has no experimental perturbation-response input.

**Reversal.** A written artifact plus an allowlist entry can enable one named flag. That change gets its own decision-log entry and does not rewrite these defaults in place.

**Next.** C01: inspect official validation controls in backed or chunked mode and write hashes, without a full dense load.
