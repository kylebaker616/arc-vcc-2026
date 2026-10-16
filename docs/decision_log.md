# Decision log

Append-only. New entries go at the top. An entry records the decision, the evidence that was actually in hand, and what would reverse it.

## 2026-10-16 — C06 official count file is packaged

**Decision.** The restored official controls pass the C01 hashes, so C06 is ready for C07 on the packaged file. C08 is not ready. Do not refit W1. Do not promote GWPS, DepMap, PIE, or W2-R. Do not claim an official score. Do not run `vcc submit` from this step.

**Evidence.** `manifest.json`, `gene_names.csv`, `pert_counts.csv`, and `context_A.h5ad`, `context_B.h5ad`, and `context_C.h5ad` in `${VCC_DATA_ROOT}` match the C01 SHA-256 values. Each context is 18,400 by 18,533 CSR NTC cells, integer-valued, with 46 `ntc_id` guides and the official gene order. The frozen checkpoint weights SHA-256 is still `fa08a476e8edd85b8ca23fe906c8c47ca0c446000a224240f1e55524c33fc876`. File SHA-256 `03ea3400c5112f2501b9a2fb6055d26fd5ebee86539d69b4ea37eaaf201ab1f2`, the family checkpoint, and the sidecar were unchanged before and after generation. Sealed Jiang byte hashes still match. λ remains 1. Every official target receives the same training-center profile. 6,840 genes are on the official axis and 11,693 stay at the NTC rate before renormalization.

The preregistered comparator does not flag the center. Total variation is 0.037903 on A, 0.032137 on B, and 0.030500 on C, all below 0.25. Composition mass ratios are 0.946385, 0.963439, and 0.970152, inside [0.5, 2]. No supported on-axis gene has absolute log2 fold-change above 1. Multinomial zero-rate MAE on the zero-effect arm is 0.045250, 0.043701, and 0.036295, all below 0.20. Realized library sizes are a subset of the measured NTC depths. Control zero fractions are 0.677689, 0.702215, and 0.682664. The 400-cell W1 diagnostic zero fractions are 0.657541, 0.693758, and 0.661597. NB dispersion was measured (median phi 0.416217, 0.295332, and 0.369104) and was not used for sampling.

`predictions/c06/validation_model.h5ad` is 17,465,783,253 bytes, SHA-256 `91ec101f8b2109a1063ccafbe7a357128da6e2a1c714466539c2c20de373fafd`, 360,000 cells by 18,533 genes, 2,175,878,738 stored entries, int32, no explicit zeros and no negatives. Median library size is 20,037. `vcc prep --dry-run --json` exited 0 in 908.787 s. `vcc prep --force --json` exited 0 in 344.088 s and wrote `predictions/c06/validation_model.vcc`, 3,855,226,880 bytes, SHA-256 `84d22f3723c485e12560129ba5c03f03e4ef3b4701b113179cf40d5310c5d9fc`. Prep reports 120,000 cells in each of A, B, and C, verified targets, and no gene reordering. The decoder step body took 3,932.228 s. Its own peak RSS was 336,158,720 bytes. The `vcc prep` process was observed near 38.5 GB RSS. GPU-hours were 0. Cost was $0. PDS, EXPR, JAC, NMAE, FID, and REACH stay null. `uv run ruff check .` passed. `uv run pytest -q --tb=line` reported 117 passed, 7 warnings, in 42.65 s.

**Consequence.** C07 may score this file and must keep the count-distribution result beside any number. C08 waits on C07. The shared training-center response is still a biological zero-shot, not a target-specific model.

**Reversal.** A failed official `vcc prep`, a changed checkpoint or sealed hash, or a later measured total variation above 0.25, mass ratio outside [0.5, 2], or zero-rate MAE above 0.20 would remove C07 readiness. A training-fold λ below 1, or a registered challenger that beats this file, would replace the biology without deleting this artifact.

**Next.** C07 scoring only. No `vcc submit` until that score is reviewed.

## 2026-10-16 — C06 decoder is implemented; official packaging is blocked

**Decision.** Do not call C06 ready for C07 or C08. Keep the frozen essential-only checkpoint `checkpoints/c05/w1_dev_whole_context.npz`. Do not refit W1. Do not promote GWPS, DepMap, PIE, or W2-R. The count decoder is the distribution-faithful multinomial champion, but it cannot build the 360,000-cell file until the measured NTC matrices are restored.

**Evidence.** The checkpoint still matches weights SHA-256 `fa08a476e8edd85b8ca23fe906c8c47ca0c446000a224240f1e55524c33fc876`. Its file SHA-256 was `03ea3400c5112f2501b9a2fb6055d26fd5ebee86539d69b4ea37eaaf201ab1f2` before and after this step. The family checkpoint and the sidecar were unchanged. Sealed Jiang byte hashes still match. λ = 1, shrunk coefficients are 0, and the maximum absolute difference across all 300 official targets is 0. Training overlap with the panel is 0 of 300, so every panel target is the training center. On the official 18,533-gene axis, 6,840 genes carry that center and 11,693 stay missing. 386 Stage-A genes are absent from the official axis and are not added. The center is finite: minimum log2 fold-change −0.966420, maximum 0.558313, and no gene exceeds absolute log2 fold-change 1. That describes the Stage-A vector. It is not a count-distribution test.

`gene_names.csv` and `pert_counts.csv` match the C01 SHA-256 values. `manifest.json`, `context_A.h5ad`, `context_B.h5ad`, and `context_C.h5ad` are not in `${VCC_DATA_ROOT}`. `vcc whoami` is not logged in, so those files were not downloaded. No library-size pool or gene composition was invented from the 20,000 UMI figure. No `.h5ad` or `.vcc` was written for the official panel. `vcc prep` and `vcc submit` were not run on an official file. `vcc` 0.2.2 is installed.

The zero-effect comparator did not run on the official controls. Its result is unmeasured, not a finding that the center is implausible. Fixture tests did run the comparator: a mild center stayed under the preregistered total-variation threshold of 0.25, and an 8-fold shift on a high-mass gene was flagged and still wrote integer counts. A streamed fixture H5AD passed `vcc prep --dry-run` with the fixture's own gene and target lists. That fixture is not a submission.

`uv run ruff check .` passed in 0.169 s. `uv run pytest -q --tb=line` reported 117 passed in 46.87 s. The C06 step body took 0.498 s and peak RSS was 200,368,128 bytes. GPU-hours were 0. Cost was $0.

**Consequence.** C07 has no packaged validation file and no measured NTC-versus-W1 count comparison. C08 should not treat this step as decoder QA or as an official score. The packaging blocker and the unmeasured count-distribution comparison are the same missing files.

**Reversal.** Restoring `manifest.json` and the three context H5AD files at the C01 SHA-256 values, then rerunning `uv run vcc26 decode-c06`, replaces this block. A later `vcc prep` acceptance is required before C07. A measured total variation above 0.25, a composition mass ratio outside [0.5, 2], or a multinomial zero-rate MAE above 0.20 on the real controls would be a count-distribution blocker even after the file exists. None of those numbers were observed here.

**Next.** Restore the official NTC matrices. Do not refit W1. Do not open sealed Jiang responses. Do not promote GWPS, DepMap, or PIE.

## 2026-10-16 — C05 essential-only W1 checkpoint

**Decision.** GO for C06 on the essential-only checkpoint `checkpoints/c05/w1_dev_whole_context.npz`. Do not replace that baseline with GWPS. Do not refit W1 on Jiang labels. The count decoder was not called.

**Evidence.** Training used only `replogle_k562_essential` and `replogle_rpe1_essential` (2,395 targets, 7,226 shared genes). Seed 0, rank 16, fold `dev_whole_context`. GWPS was not in the fit. Jiang A549 stayed the development proxy: 42 seen and 176 unseen. The four sealed Jiang contexts were byte-hashed only. Sealed manifest SHA-256 remains `780163a4e2b4d46f75b92fe8011eae612e108632a6fb7025bff17dddde25f0f7`. Official panel overlap with the essential training targets is 0 of 300.

Leave-one-training-context-out mean squared error selected λ = 1.0 for both the gene-space B2 and the program-space W1. Program-space mean MSE on the grid was 0.323974, 0.296599, 0.278108, 0.268503, and 0.267783. The saved checkpoint is therefore the training-center prior (`vcc26.w1_lowrank.v1`, weights SHA-256 `fa08a476e8edd85b8ca23fe906c8c47ca0c446000a224240f1e55524c33fc876`). Target-specific residual Pearson on A549 is undefined for that checkpoint. Response Pearson of the center versus Mixscale truth is 0.024657 overall, 0.069079 on the 42 seen targets, and 0.014056 on the 176 unseen targets. A λ = 0 sensitivity, not selected on Jiang and not saved as the checkpoint, has seen residual Pearson 0.207053 (sign agreement 0.544444, inverse rank 0.153241). Unseen targets still receive the center, so their residual Pearson stays undefined. B0 residual Pearson is 0.654911 with inverse rank at the tie value 0.009132; that correlation is the negative of the Replogle mean against a near-zero Mixscale profile, not target identity.

These numbers are Jiang Mixscale log2 fold changes against Replogle CPM log2 fold changes. PDS, EXPR, JAC, NMAE, FID, and REACH are null. `scientific_gate` is `proxy_only`.

The published C04B source-only correlation 0.3271922487831308 was reproduced exactly when K562 essential and K562 genome-wide were treated as separate donors. Grouping them as one biological cell line drops the mean to 0.13104745309507254. The K562 holdout falls from 0.554762 with GWPS in the donor set to 0.162472 without it. The RPE1 holdout stays 0.099623. The published 0.327 does not survive that correction. C04B magnitude correlation still worsened from 0.189173 to 0.164273. GWPS stays `registered_not_promoted`. No GWPS W1 was fit.

The family diagnostic on `7BS N6-adenosine DNA/RNA methyltransferases` also selected full shrinkage. K562 scored METTL16 and TFB2M (TFB1M absent) at response Pearson 0.001527. RPE1 scored all three at 0.084366. Residual Pearson is null in both. That checkpoint is not the submission artifact.

`uv run ruff check .` passed. `uv run pytest -q` reported 107 passed in 37.13 s. The report-producing fit used `OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=8`, and `MKL_NUM_THREADS=8`, then `uv run vcc26 train-c05` with the C04 processed directory, `checkpoints/c05`, the GWPS h5ad for the grouping audit only, and `/workspace/vcc-data/pert_counts.csv`. Report duration was 48.236 s. Peak RSS was 4,054,974,464 bytes. GPU-hours were 0. Cost was $0. The checkpoint is gitignored and lives under `/workspace`.

**Consequence.** C06 loads this checkpoint and builds the count decoder. Every official validation target is absent from essential training, so Stage A emits the training center on the 7,226-gene axis and leaves genes outside that axis missing. Do not open sealed Jiang responses. Do not retune λ on A549. Do not swap in GWPS before the October 18 file exists.

**Reversal.** A training-fold objective that selects λ below 1, without using Jiang or official labels, would replace the center with target-specific coefficients and require a new weights hash. A grouped donor audit in which the corrected source-only correlation stays within 0.01 of 0.327 and magnitude correlation does not worsen would reopen a GWPS W1 challenger after the first submission, not instead of it.

**Next.** C06. Decoder only. No new data branch.

## 2026-10-16 — C04B K562 GWPS coverage and optional retrieval

**Decision.** GO for the registered optional same-target retrieval challenger. Do not replace the essential-only C04 tables, the sealed folds, or the count decoder. No C05 decomposition checkpoint exists, so this result is not a submission swap.

**Evidence.** Figshare article 20029387, file 35774443, is `K562_gwps_raw_bulk_01.h5ad`, 374,587,922 bytes, CC BY 4.0. Live computed and supplied MD5 are both `4570b53c9d62ff6df281e622f0350060`. The local file matches both, and its SHA-256 is `7cec96b3b76169abbf6b6ab9d10bf00d71d942d89e63292351f745e130b154db`. The article text, not the empty h5ad `uns`, says K562 genome-wide collection is day 8 and K562 essential collection is day 6. RPE1 essential is day 7.

The essential K562 expression axis contains 241 of 300 validation targets, and 0 of those 300 are essential-screen perturbations. GWPS targets 272/300. Its expression axis contains 231/300, including two expressed genes that are not targeted (`HEATR6`, `TAF4`) and excluding 43 targeted genes that are absent from that axis. Of the 272, 258 pass the local QC rule (finite `pct_expr` and at least 50 filtered cells on the largest guide) and 139 also have knockdown `-pct_expr` ≥ 0.5 and energy-test p < 0.05. Fourteen targeted panel genes fail that QC rule. Twenty-eight panel genes are absent. Genome-wide, the file has 9,866 targets, 9,119 QC-valid and 4,101 strong. That is not Molina–Zhang's published 7,827.

Jiang A549 stays 218 targets. The essential training universe still sees 42 and misses 176. Adding GWPS, without opening sealed contexts, sees 187 and misses 31. The training-target union grows from 2,395 to 9,870. Official genes with a measured essential expression symbol go from 9,359 to 9,387. The earlier 9,357 figure was not reproduced by this intersection.

Train-only retrieval on the frozen essential profiles selected shrinkage 0. Leave-one-training-context-out residual Pearson was 0.131 without GWPS and 0.327 with GWPS weight 1. On the 42 A549 targets present in both donor sets, template-removed Pearson moved from 0.123 to 0.241 (mean paired delta 0.118; 36/42 improved). Sign agreement moved from 0.542 to 0.608. Cross-target magnitude correlation did not improve (0.189 to 0.164). The 145 GWPS-only A549 targets have GWPS residual Pearson 0.394; the essential arm has no target-specific residual there, so they are outside the paired delta. Thirty-one A549 targets remain unseen. No A549 label entered the fit. The count decoder was not called. This is not an official 300-target score.

`uv run ruff check .` passed. `uv run pytest -q` reported 100 passed. Peak RSS was 1,982,025,728 bytes. Wall clock was 87.174 s. GPU-hours were 0. The C04 npz hashes and the sealed-fold sha256 `780163a4e2b4d46f75b92fe8011eae612e108632a6fb7025bff17dddde25f0f7` still match.

**Consequence.** C05 may still train the essential-only W1 on `dev_whole_context`. The GWPS file is an eligible extra donor for a later paired run. It is a different guide library and a day-8 collection, not a duplicate of the day-6 essential screen.

**Reversal.** A paired official-style score in which the GWPS arm loses template-removed identity, or a checksum/license change, returns this to DEFER. A magnitude-only gain would not have met the preregistered rule.

**Next.** Keep the essential path as the submission baseline. Use the GWPS donor only in a registered comparison against that baseline.

## 2026-10-16 — C04 licensed contexts and folds

**Decision.** Train later models on the two Replogle essential pseudobulk screens, K562 and RPE1. Hold out Jiang A549 as the development context. Seal Jiang BXPC3, HAP1, HT29, and MCF7. Keep Jiang K562 out of both training and the independent test. Do not train on the Arc 2025 H1 reference or on the third-party v0.2.0 benchmark tables. Do not run C04R. Leave PIE and W2-R deferred.

**Evidence.** Figshare article 20029387 is CC BY 4.0. The two essential raw-bulk files are 79,766,954 and 95,350,546 bytes, and both MD5 checksums match Figshare. Zenodo 14518762 is CC BY 4.0; `DE_results_all_pathway.zip` is 324,112,587 bytes and its MD5 matches. The union of training targets is 2,395. Jiang A549 has 218 targets, 42 of which also appear in training and 176 of which do not. The sealed manifest sha256 is `780163a4e2b4d46f75b92fe8011eae612e108632a6fb7025bff17dddde25f0f7`. Eight context tables exist, seven of them independent of the K562 name collision, so sealed confirmation is registered and was not used for selection.

The never-trained target set is the alphabetically first HGNC group with 3 to 40 training members: `7BS N6-adenosine DNA/RNA methyltransferases` (`METTL16`, `TFB1M`, `TFB2M`). HGNC's download page says no restrictions are imposed on access or use. DepMap was not downloaded. Nadig GEO matrices were not downloaded because the FTP listing does not state a copyright license.

`xinyizhanglab/perturbation-decomposition` commit `a15214780619736d393f40240e56ba992fd416a3` has no GitHub SPDX license and no LICENSE file. `data/processed` and `results/` are absent. Molina–Zhang status is `BLOCKED`. The PIE checkpoint content length is 966,412,013 bytes and was not downloaded. Entrant category is unverified, so PIE is `DEFER`. The H1 count file is 15,482,497,461 bytes and was not downloaded.

`reports/steps/C04.json` records status `pass`, peak RSS 3,112,816,640 bytes, wall clock 147.693 s, GPU-hours 0, and cost $0. W1 does not read the response files.

**Consequence.** C05 may fit on `dev_whole_context` and score Jiang A549 only. It must not open `data/processed/c04/sealed_fold.json` to choose a model. Jiang log2 fold changes are Mixscale values, not CPM, so a gain on A549 is not a same-assay Flex result. C04R stays blocked until a LICENSE file and the processed tables exist at a pinned commit.

**Reversal.** A stated Nadig license, a human confirmation for the 15.48 GB H1 object, or a verified Molina–Zhang LICENSE plus processed files would reopen those sources. A family file with a different eligible group would replace the three methyltransferase targets only if the selection rule itself changes before any fit.

**Next.** C05 on this worker, using the development folds only.

## 2026-10-16 — C03 worker is up

**Decision.** Treat the already-provisioned RunPod pod as the C03 worker. Do not create another pod, call the RunPod API, or read a token. Training and large downloads stay out of this step. PyTorch stays uninstalled.

**Evidence.** The owner said this pod was already running and that `scripts/bootstrap_runpod.sh` had finished, then asked to close C03. `reports/steps/C03.json` is `pass` at 2026-10-16T16:45:51Z. Owner approval is `approved`. `pod_created_by_agent`, `payment_by_agent`, and `credentials_exposed` are false. Agent-created GPU hours are 0 and agent-created cost is $0.00. The published card is unchanged: Community RTX 3090 at $0.22/hour projects $6.67 for one GPU hour plus 14 days of a 200 GB network volume. That figure is not a checkout quote.

The guest shows pod `rr8h53swwuhxzz` in `EU-CZ-1`, one NVIDIA GeForce RTX 4090, `nvidia-smi` memory 49,140 MiB total and 48,536 MiB free, driver 610.43.02. RunPod advertises 42 vCPU and 167 GB RAM. The cgroup quota is 40.86 cores and memory max 166,999,998,464 bytes, with about 165,028,061,184 bytes of headroom when the report was written. Both floors (8 vCPU, 64 GB) are met. `nproc` shows 256 and `/proc/meminfo` shows about 1,008 GB; those are the host, not the pod quota.

`/workspace` is MooseFS `mfs#eu-cz-1.runpod.net:9421` (`fuse`), volume id `21csxo8r3v`, and it is a different filesystem from the container `overlay` on `/`. `df` on that mount reports the shared cluster, not the purchased quota, so the 200 GB proposal was not re-measured from inside the guest. Container disk has about 36.6 GB free of 37.6 GB. `VCC_VOLUME_KIND=network`. Data and checkpoint directories exist on `/workspace`. `vcc-worker.env` caps BLAS and OpenMP at 41 threads, the cgroup quota rounded up.

`uv run pytest -q` reported 80 passed in 43.78 s. `vcc 0.2.2` answers `--version` and `--help`. `vcc` is linked at `/usr/local/bin/vcc`. Torch is not installed, so CUDA is not available through PyTorch. The CUDA group was not requested. No training process and no large download ran. The bootstrap exits. The image's nginx proxy was already listening; these scripts did not start it. A platform API key is present in the pod environment and was not read or written into the report.

**Consequence.** C04 may use this worker. Stop the pod from the RunPod UI when the session is over. Pull reports first. Checkpoints belong on the network mount. Stopping ends GPU billing. The network volume keeps billing until that volume is deleted. Replacing the pod does not keep a pod volume; this mount is the network volume.

**Reversal.** A cgroup limit under 64 GB or 8 cores, a persistent root on the container overlay, or `VCC_VOLUME_KIND` other than `network` puts the worker back to blocked. A live UI price is still the billing number; the published $0.34/hour 24 GB 4090 card does not describe this 49,140 MiB GPU.

**Next.** C04 on this worker when that step starts. C03 does not download the training corpus.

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
