# ARC VCC 2026 — Cursor Execution Prompts + Frontier Research Gate 01

**Version:** 1.6 · **Date:** October 16, 2026 · **Companion to:** `ARC_VCC_2026_Winning_Engineering_Roadmap.md` v2.8

**Purpose:** Start now, spend minimally without compromising the science, obtain a functioning *trained* and rules-defensible VCC 2026 validation submission and a real offline scientific benchmark, then use independent frontier-model reasoning to choose the **next research direction**. This runbook covers **Gate 01 (the first October 18 baseline/triage decision)**, not the entire final-round campaign.

**Important definitions:** (a) **Format gate:** official `vcc prep` accepts the actual 360,000-cell model-generated validation file. (b) **Public gate:** Arc scores an actual A/B/C submission. (c) **Scientific gate:** on *public experimentally measured data withheld from training*, our model is compared with controls/global-template baselines under an evaluator aligned with the 2026 metric profile. Public H1 benchmark scores are *development diagnostics*, **not** official 2026 A/B/C leaderboard scores. The scientific gate is permitted to report insufficient evidence; never invent a held-out score.

**Time sequence:** C00 → C01 → C02 (locally); **C03** opens RunPod; C04 → C05 → C06 → C07 on RunPod; C08 locally compiles the evidence. Run frontier *Scout A and Scout B* while C03–C07 are in progress; the adjudicator only acts after the evidence is assembled. Ask a human before any actual VCC submission or paid cloud provisioning.

---

## C04B hotfix — actual target-label coverage changes the C05 data priority (v1.6)

**Read** `docs/C04B_GWPS_DATA_PRIORITY_ADDENDUM.md` and run `scripts/c04b_gwps_audit.py` on RunPod after downloading the official Figshare **K562 genome-wide raw pseudobulk file**. C04 essential-only screens have **0/300 exact target overlap**, not merely low coverage. The user/agent estimated that 241/300 panel genes are expressed in K562; **this does not prove that 241 are observed, QC-valid perturbations in the new file**. Explicitly inspect `obs` target labels, controls/guide metadata, response quality and missingness; require source MD5 and SHA256. Do not load the full matrix, open sealed Jiang, or silently replace W1 baseline. C04B is a **parallel urgent source acquisition**, not a replacement for C05/C06 submission gates.

**Corrected research sequence:** Protect and record two-source C05 W1 baseline → simultaneously audit 375-MB GWPS → compare one GWPS-augmented W1 / trained retrieval model on *exactly the same* Jiang development fold → choose following experiments from measured behavior. DepMap remains useful for low-signal/absent targets; Nadig is next to add donor contexts, **not assumed to add novel panel target identities**. PIE/H1 remain conditional. Recompute Jiang A549 seen/unseen classifications for the *augmented* training universe; the old 42/176 is only applicable to the original frozen corpus.

**Report required by GPT-GATE01:** exact 300-panel observed-target overlap vs usable-QC-target overlap, per-target response quality, number of newly supervised expression genes (if any), original-vs-augmented paired score deltas on proper 218-target **proxy** diagnostics, data-manifest/source hashes, and whether this addition *actually* improves target-specific response. Do not report original A549 outcomes as direct evidence of performance on the official 300-target A/B/C or unseen D/E/F panels. Any new public response vectors used for inference are authorized via the organizer's October 16 reply but must be selected by a trained algorithm, with complete source and fold provenance.

**Optional Cursor prompt C04B (run on RunPod, no restart):**

```text
You are implementing urgent C04B GWPS data-acquisition and coverage QC for our personal ARC VCC 2026 repo. Read docs/C04B_GWPS_DATA_PRIORITY_ADDENDUM.md, docs/ARC_VCC_2026_Winning_Engineering_Roadmap.md and all C04 manifests. Keep original C05 baseline, sealed folds, exact controls and decoder unchanged. Check Figshare article 20029387 and file 35774443 live metadata, download only K562_gwps_raw_bulk_01.h5ad on persistent storage, verify actual MD5 and SHA-256, and inspect target labels in .obs using backed mode. Run scripts/c04b_gwps_audit.py with correct official panel path and explicit obs-column arguments if needed. Separately quantify raw target presence and QC-valid/strong-response donor coverage; compare expected 241 expressed targets with actual targeted entries, and correct mistaken assumptions. Record source collection day 8 vs essential day 6. Measure training target union after GWPS and Jiang A549 seen/unseen reassignment without touching sealed contexts. If time remains, build a **registered optional** C05-GWPS W1 and trained same-target retrieval comparison against unchanged W1 on identical dev data, same count decoder, train-only hyperparameters. No test labels in fitting. If integration threatens a valid first submission, stop at the coverage report and queue the challenger. Return exact verified counts, files/checksums, runtime/billing estimate, tests, and GO/DEFER reason.
```

---

## October 16 organizer clarification — implementation changes (v1.5)

**Written answer received:** (1) unrestricted competition-side **inference-time retrieval**, with a prohibition on **manual curation of experimental data specifically for the challenge**; (2) **yes** to our proposed trained-response → statistical count decoder and metric calibration; (3) PIE code/checkpoints allowed for **noncommercial entrants**; commercial entrants need a checkpoint license (90-day VCC trial available). Archive the **original full email** and verify entrant capacity/employer IP obligations separately. These organizer answers supersede earlier “Q1/Q2/Q3 pending” guards in the old instructions; the original baseline remains the cheapest path to a valid submission.

**C04 addition:** Create a rights- and fold-clean `donor_response_memory_manifest.csv` with donor `dataset_id`, context, target, number of guide/replicate observations, assay/modality, response representation, coverage of validation targets and global novel-target targets, gene-axis mapping, and license. Do not build an expensive vector DB yet. Audit PIE checkpoint/code weights, anonymous-context inputs, preprocessing, approximate memory/inference cost, and entrant status; produce `pie_readiness.json`. Do not download massive weights unless needed for a verified quick run.

**C05 conditional fast experiment (W2-R):** After a working W1 model and honest whole-context split, train a donor-response retrieval-and-gating predictor whose memory contains permitted public **TRAIN-FOLD** perturbation summaries. For a target with source-context measurements, learn donor weights from source/target *control embeddings*, source QC and response uncertainty; transform/recalibrate effects to recipient using fitted parameters. No target-specific hand-picked overrides. Fallback to W1/H-ID when donor target is absent. Compare W1, an untrained equal-donor mean, **trained W2-R**, and (if available) H-MZ/H-ID with identical decoder/seeds/holds. Include leave-whole-context-out and globally-never-trained-target tests (the latter excludes target measurements from the memory in all contexts). If shared targets are unavailable or this would delay a valid Oct 18 submission, mark `DEFER` and resume normal C05/C06.

**C05/C07 optional PIE experiment:** If user participation is genuinely **noncommercial**, load a pinned PIE model checkpoint in an isolated RunPod branch; use supported anonymized or missing-context metadata handling and official NTC features (never invent identities). Audit gene axes/output scales and compare PIE-alone + existing Stage B against W1 and W2-R on the same independent folds. Capture usage rights and SHA/source provenance, runtime, RAM/VRAM and per-metric results. If not ready, defer; do not let an unverified checkpoint block C06.

**C06 addition:** Q2 cleared; keep a simple NTC-conditioned biological count generator as the champion and optionally fit a scorer-calibrated shared-parameter decoder **only on development/training folds**. Compare same frozen Stage-A biological predictions under both decoders; check all six component scores, CPM/mean agreement, dispersion/zero rates, depth distributions and count-level biological coherence. No arbitrary test-target-specific p-value forcing, manual experimental-row copying, or score-only hacking.

**GPT-DATA-PRIORITY addition:** Assess (A) availability/quality/license of donor perturbation memory, (B) same-target/source-context overlap, (C) novel-target fallback coverage, (D) feasibility of a trained W2-R fast test, (E) PIE checkpoint readiness and anonymous-context inference, (F) whether a statistical decoder needs work now versus after Stage A. Return `RUN/DEFER/BLOCKED` for W2-R and PIE, with human hours, CPU/GPU needs and coverage; do **not** select a winning architecture without experimental evidence. The scouting reports predate this permissions answer and must be treated as stale **only on legality**, not scientific evidence.

**Gate 01:** Add optional W2-R and PIE rows to the evidence packet **only if they were actually run**. Never describe new permission as an observed gain. Rank the next experiment by expected D/E/F **total score** improvement per engineer-hour, not the biggest first-vs-second leaderboard metric gap.

---

## October 15 research audit — new executable challenger, no new mandatory gate (v1.4)

The external therapeutic-prediction report *confirms* the Scout A/B hypotheses rather than justifying a new transformer or context-acquisition program for VCC. The important new engineering resource is the published [Molina–Zhang response-decomposition code and processed benchmark](https://github.com/xinyizhanglab/perturbation-decomposition). Published assets include prepared K562/RPE1/HepG2/Jurkat CRISPRi pseudobulk and DepMap embeddings; the README claims ~10 minutes/line on **within-CL CPU Ridge**, not an established runtime for cross-CL transfer or our fold redesign. Audit code/data/checkpoint licenses separately before copying anything into the project.

**Keep C00–C08 as-is in order; make C04R optional and nonblocking.** At C04 inventory the repository and data rights. Once the minimum actual C04 training folds exist, optionally reproduce its compact Ridge implementation in ≤60–90 minutes (Mac CPU if RAM fits; otherwise RunPod CPU). At C05 compare a **fresh-trained** author-style response-aligned Ridge (`H-MZ`) against W1 and a simple direct feature-Ridge with frozen folds and shared decoder. Do not reuse the authors' saved holdout predictions as our independent evaluation. A published cross-line `pref` score is a diagnostic of *template-removed signal*, not official PDS or a full 300-target six-score validation result.

**Additional offline diagnostics for C05/C07:** train-template-removed Pearson, target perturbation inverse rank/retrieval, train-justified effect-weighted error, direction and responder-confidence calibration. Diagnostic weights based on *ground-truth DE* are allowed only within the locked evaluation code, not passed into training or inference for that fold. Record both full-effect diagnostics and the six official metrics wherever valid; a gain in one diagnostic cannot override a loss in reference-scaled aggregate or a rules failure.

**Competitive relevance:** The useful opportunity is recovering target-specific response residuals on genuinely new contexts and target genes. An acquired context measurement ladder (`k=1/4/16/64`) is not available on D/E/F, so no pre-final engineering allocation. Keep the Oct 18 first gate and the C01A + C04 → GPT-DATA-PRIORITY → C05 order; GPT-DATA-PRIORITY now decides whether the prepared author data can speed up our **existing** H-ID branch without contaminating held-out folds.

---


## October 14 dataset-and-paper priority patch — how the prompts change

This runbook now incorporates the “Update Plan Priorities” cross-project review of `https://virtualcellchallenge.org/app/datasets`, the *Cell* 2026 commentary (DOI `10.1016/j.cell.2026.08.004`), and Arc's October 1 2026 assay methods article. **No reset; Gate 01 stays October 18.** The task is zero-shot unseen-context **CRISPRi × 10x Flex** prediction. Arc curated perturbations with ≥80% **median observed on-target** reduction and targeted ~20k **median UMIs/cell**. **Neither number is a per-target oracle nor a hardcoded decoder parameter.**

- **C01 on M1:** inspect official context/control `.h5ad` in backed/chunked mode. Summarize per-context total-count quantiles, observed detection rates, zero/dispersion proxies, `ntc_id` or guide labels when present, gene-axis mapping, panel overlap and exact source hashes. No full dense allocation.
- **C04 on RunPod:** label and prioritize *causal CRISPRi* training sources. Replogle/Nadig → response supervision; Jiang → cross-context folds; 2025 H1 Flex → decoder/assay calibration and supplementary labels; scBaseCount/Tahoe → optional later context representations. Assay and modality must be explicit fields. Do not force an enormous 2025 H1 download before training a minimal baseline.
- **C05 on RunPod:** maintain B0–B3 primary baseline ablations and report OOD error stratified by assay, cell line and perturbation strength if measured. Log efficacy-label availability but **do not block** on fitting an efficacy head. Pre-register Gate 02 test: **with/without learned efficacy conditioning** on the same sealed validation protocol.
- **C06 on RunPod:** generate fresh counts conditioned on empirical NTC depth **distribution**, detection/dispersion and technical variability of 10x Flex; avoid setting every cell to 20,000 UMIs. Log optional NTC-guide variation instead of forcing it.
- **C07/C08:** log cross-assay mismatch and **decoder realization loss** separately from biological prediction quality; pass targeted prioritization recommendations to frontier GPT. Put H-ID target-specific regression, H-CAL calibration, and H-DIST decoder diagnostics in a **conditional Oct 19–21** queue based on observed C05/C07 failure; efficacy-conditioned and advanced Flex-calibrated ablations remain available but are not automatic first choices.

**Frontier decision instruction:** Do not choose novelty over empirically demonstrated OOD gains; don't mistake the 80% selection threshold for genome-wide effect size. No direct published response memory, no PIE licensing assumptions, no guessed cell-line IDs.

## October 14 scout synthesis patch — Gate 01 changes (v1.2)

Independent `SCOUT_A.md` and `SCOUT_B.md` independently prioritized **learned target functional priors** and **small uncertainty/calibration models**, and warned that correct generic mean-expression reconstruction can conceal poor **PDS target discrimination**. These are research hypotheses, not outcomes. See master roadmap v2.4, Scout synthesis section. The October 18 submission/engineering gate stays unchanged.

**C04 additions:** report how many *whole CRISPRi contexts*, shared targets, genuinely **unseen gene targets** and licensed/joined coessentiality/functional vectors exist. Register a never-trained-target panel across *all* training contexts, ideally family-blocked. A sealed independent context requires enough contexts **beyond** development and training; mark absent/underpowered honestly. Freeze train-only response/program projection and assay transforms. Store `reports/feature_coverage.csv` (feature source/license/join rate/held-out novel target availability).

**C05 additions:** preserve B0–B3 and fit W1. If functional features are available **without delaying the public-entry mainline**, timebox an independent **H-ID direct primal ridge** that maps target functional vectors plus context-control features to train-only response-program outputs, without reading any public experimental response files at inference. Compare W1 vs direct ridge vs shuffled-functional-feature control on identical folds and the **same Stage-B decoder**. Also produce the diagnostics needed to choose H-CAL later: sign reliability vs effect magnitude, predicted-vs-true DE yield, target-specific residual separation and proxy PDS. Do not call a subset panel's PDS a 300-target official metric.

**C06–C07 additions:** keep default distribution-faithful NB generator and random seeds fixed for all Stage-A head comparisons; report predicted-vs-realized pseudobulk/LFC discrepancy and Wilcoxon significance drift as **decoder realization loss**. Only consider H-DIST copula sampler after the complete entry is safe and the diagnostic shows a material problem. For the panel-wide EXPR score recompute from the full selected bootstrap panel. Report unscaled errors separately from reference-scaled scores, and distinguish exact 300-target official PDS from any subset proxy.

**C08 frontier decision order (v1.3 adds H-AMP and H-DE):** if PDS/residual target identity is weak, prioritize H-ID; if identity is present but magnitude/direction/DE coverage is miscalibrated, prioritize H-CAL; if biological predictions are good but count realization is bad, prioritize H-DIST. If datasets or scorer references are missing, return `BLOCKED`/`INCONCLUSIVE` instead of choosing from speculative numbers. Scout outputs are attached to the adjudicator, not treated as scoring evidence. **No new prerequisite step was added**.

## October 14 Illumina competitive audit — pre-gate amendment (v1.3)

**Verified input scope:** User screenshot of validation leaderboard at approximately 20:42 Central, Oct 14. Illumina AI / iCell: total **0.4610**, components **PDS 0.874, EXPR 0.787, JAC 0.088, NMAE score 0.419, FID 0.153, REACH 0.444**. Second-place snapshot: **0.3304**. These are **scaled scores**; the small-font numbers underneath are **raw quantities** and error metrics invert direction. Model and training data underlying iCell are unknown. Illumina's Billion Cell Atlas program is public but cannot be attributed to iCell without evidence. The official normalized metric formula is $s=(u-b)/(r-b)$ with six components equally weighted in each context, then three contexts averaged. **Do not overfit to leaderboard opponent numbers** or infer hidden response labels. Refer to roadmap v2.5 for detailed sensitivity table and empirical score-benchmarks.

**Implementation delta, without restarting Cursor:**

- **C04:** preserve guide/replicate, assay, context, and target labels needed for *train-only* effect-size strata; report how many whole held-out contexts/targets support response-magnitude, sign, and DE calibration. If no honest held-out raw perturbation counts exist for DE/decoder, mark blocked rather than fake a metric. Freeze train-only feature transforms.
- **C05:** add **expression-strength diagnostics** by held-out response magnitude quartiles, response-program reconstruction, and context/target class. Ensure EXPR's full-panel numerator and denominator can be recomputed from target-level *unscaled numerator/denominator contributions*, not mean(per-target MSE). Add truth-vs-predicted signed-responder reliability, DE set predicted/true cardinalities, error decomposition between amplitude and direction, and raw/normalized effect magnitude. **Do not use held-out reference values as model features** or train to match iCell's public metric values. Prespecify H-AMP global vs hierarchical magnitude correction and H-DE sign/responder head for post-baseline tests.
- **C06:** log Stage-A intended pseudobulk/LFC/DE probabilities versus Stage-B realized mean/LFC/significant sets so we can quantify whether count synthesis destroyed signal. Fitting a decoder to genuine train-fold biology is valid; arbitrary p-value manipulation is not. Keep same decoder across biological-model comparisons.
- **C07:** add `reports/gate01/score_opportunity.csv` with each candidate's *measured held-out six scaled component deltas* versus frozen baseline (where anchors allow), bootstrap confidence, worst-context effect, and **net = sum(component deltas)/6**, plus *human hours, paid compute, candidate licenses, predicted failure mode*. If only raw/proxy metrics are available, mark all `scaled_aggregate_delta` **NA**, record metric anchors missing, and rank by **qualitative evidence / cost** instead. Add separate columns for `raw_metric`, `scaled_component`, `reference_span`/anchor provenance. Calculate EXPRESSION panel-wide raw ratio correctly, not per-target averaging. Opponent gap is for targets/research context only; do not assume one leader's six-score vector is attainable via summing disconnected separate models.
- **C08:** force the evidence packet to include **(i)** screenshot provenance and rank-snapshot staleness, **(ii)** strong-vs-weak perturbation EXPR diagnostic, **(iii)** signed confidence / responder-set errors (FID/REACH/JAC/NMAE), **(iv)** score-sensitivity per reference span, **(v)** candidate's predicted *net aggregate delta* with uncertainty and cost, **(vi)** stage-A vs stage-B bottleneck, and **(vii)** one-to-two cheapest decisive experiments. Accept `MISSING` when required truth/anchors aren't available.

**Frontier judge rule:** Do NOT chase EXPR solely because iCell's gap to rank 2 is largest, or automatically chase JAC because its theoretical headroom is largest. Even an impossible-sounding move from iCell EXPR 0.787 to its scaled cap of 1 adds only 0.0355 overall, not enough alone to move 0.4610 beyond 0.50. Select the highest-value **realistic net six-metric improvement** against OUR frozen W1 on unseen contexts/targets, with an explicit uncertainty penalty, and no model-approval without results. If biological target identity is absent select H-ID; if identity exists but large-effect response amplitude is wrong select H-AMP; if confidence/DE direction and call yield are wrong select H-DE/H-CAL; if W1 and H-ID are complementary on inner folds select H-MOE; if decoder alone loses good predictions select H-DIST. Documentation adds new experiments **to Gate 02**, not prerequisites for C00–C08.

### Added paste-ready GPT prompt — GPT-COMPETITIVE-GAP (run as part of Gate 01, not before experimental data)

```text
You are an independent VCC 2026 score and science portfolio analyst. Maximize the PROBABILITY of a legally valid first place on withheld D/E/F, not the appearance of beating the A/B/C leaderboard through overfitting. Attached: roadmap v2.8, official cell-eval2 scorer definitions and reference-anchor config, our C05-C08 measured six-score matrices by context, provenance/fold manifests, Scout A/B, and (for competitor context only) the October 14 screenshot showing Illumina iCell at 0.4610 with PDS .874 EXPR .787 JAC .088 NMAE .419 FID .153 REACH .444. No inference about iCell architecture/data is authorized from six scores. Never treat public competitor score as a training label.

1. Audit availability of honest whole-context plus unseen-target biological holdouts, exact 300-panel scoring, official scaler anchors, and independent test-set coverage. If incomplete, explicitly label proxy/inconclusive.
2. For each of W1, H-ID, H-AMP, H-DE, H-MOE and H-DIST, use OUR actual measured error clusters and ablations (where available) to estimate a DIRECTIONAL six-component delta vector and risk; do not manufacture decimal score gains without held-out evidence. Compute net aggregate gain as sum of scaled deltas / 6 only if exact comparable anchors exist. Distinguish reference span leverage from feasibility of changing the raw metric. Recompute EXPR as a panel-wide ratio, never a per-target score average.
3. Find the highest-value MULTI-METRIC opportunity; special hypotheses are (a) correcting strong-perturbation response magnitude while retaining PDS; (b) train-calibrated responder-sign confidence and DE coverage improving JAC/FID/REACH/NMAE; (c) OOD model reliability routing if two experts have complementary inner-fold failures. Include surprising alternatives only if feasible before Oct 22.
4. Report stage-A vs stage-B bottlenecks; require compliance with ML-only training-versus-inference rule and rights/PIE restrictions. Penalize leaderboard overfitting, missing assay/guide matches, one-context improvements, and loss of target identity.
5. Return exactly ONE prioritized falsifiable next experiment and ONE backup with Cursor-ready steps, expected aggregate score mechanism, failure cutoff, engineer-hours and compute cost. If no OOD evidence, do not declare any experiment a winner: prioritize obtaining that evidence.
```

---

## 1. Environment allocation: Mac versus RunPod

| Step | Task | M1 MacBook Pro, 8 GB | RunPod | Why |
|---|---|---|---|---|
| C00 | Git repo, `uv`, dependency pinning, rules, agent guardrails | **Yes** | No | Small files/tests |
| C01 | Install `vcc`, authenticate, download *validation controls*, verify manifests, read H5AD in backed/chunked mode | **Yes** | Optional | Control bundle is hundreds of MB; avoid whole-file dense loads |
| C02 | Data classes, tiny synthetic matrix, sparse writer unit tests, mock end-to-end | **Yes** | No | 2 targets × 10–20 cells, small gene fixture |
| C03 | RunPod provisioning and reproducible bootstrap | Start from Mac/browser | **Yes** | Remote persistent work |
| C04 | Public perturbation dataset acquisition, pseudobulk extraction, context/target folds, H1 benchmark setup | Only code review | **Yes (system RAM ≥64 GB)** | Raw datasets 8–16+ GB each and heavy CPU/IO |
| C05 | Train simple *actual* perturbation model; OOD baseline comparisons | Tiny synthetic smoke only | **Yes** | CPU ridge/SVD likely fine; rent GPU for RAM/IO, use GPU only if speedup is observed |
| C06 | Generate full 360k-cell A/B/C AnnData, prepare `.vcc` | Tiny local test only | **Yes** | Full sparse prediction may occupy many GB in memory |
| C07 | H1 and held-out test; `vcc prep`; optional human-approved validation submission | Review reports | **Yes** | Evaluation and full output require RAM; CLI can submit remotely |
| C08 | Consolidate reports, independent model adjudication, decision | **Yes** | No | No GPU needed |

**RunPod purchasing rule:** Choose the **cheapest available machine with enough system RAM**, not the highest FLOPS. Start with **one 24-GB RTX 3090 or 4090 with ≥64 GB host RAM and 8+ vCPUs**, **150–200 GB persistent network storage** if available in the same location (or adequate pod volume plus an off-pod backup). A cheap 4090 listing that has only ~41 GB host RAM may be worse for this phase than a slower 3090 with >64 GB RAM. Check actual configuration at checkout; RunPod pricing/availability change. Avoid spot/preemptible runs until checkpoint/restart behavior is proven. A CUDA GPU is **not scientifically necessary** for ridge/SVD or count writing; RunPod is used initially for host RAM and CPUs, then for accelerators if needed.

**Billing:** Check the live console *before* provisioning. As of Oct 2026 published starting Community rates have been around **$0.22/hr RTX 3090** and **$0.34/hr RTX 4090**, with more expensive Secure options; these are not quotes, and available host-RAM configurations differ. Budget initially **$20–$60 for experiments plus storage**, then increase only for results that justify compute. Stop idle pods; storage may continue billing. Keep manifest/checkpoints/logs on the network volume **and** sync code/report summaries to Git. RunPod local pod volumes may be hard to restart on the same GPU; network volumes survive replacing a pod.

**Mac operating limits:** Set `OPENBLAS_NUM_THREADS=2`, `OMP_NUM_THREADS=2`, `MALLOC_ARENA_MAX=2` where relevant. Never call `.toarray()` / `.todense()` on a whole control or challenge prediction matrix. Do not `read_h5ad()` fully for 360k predicted cells. For exploration use `backed='r'`, row subsets/chunks, sparse reducers, small summaries. Close backed handles. Use Cursor to edit remote repo through SSH or push small commits, rather than copying massive H5ADs onto the Mac.

## 2. Initial commands that you run on the Mac

Do this in a **personal** account/project, not an employer account. Generate the token on the VCC website; never paste it into Cursor or ChatGPT.

```bash
# On macOS, assuming Homebrew is already installed:
brew install uv git
uv tool install vcc-cli
vcc --version
vcc login --token-stdin      # enter key at hidden prompt; keep it outside the repo
vcc whoami
vcc datasets list
mkdir -p "$HOME/vcc-data"
vcc datasets download controls -d "$HOME/vcc-data"
# Official archive normally uses this name; inspect filenames before unzipping.
unzip -l "$HOME/vcc-data/vcc_2026_controls.zip" | head -35
unzip -o -j "$HOME/vcc-data/vcc_2026_controls.zip" \
  'gene_names.csv' 'pert_counts.csv' 'manifest.json' -d "$HOME/vcc-data"
vcc prep --help
vcc sample --help
```

The `vcc` sample path is **only** an engineering smoke test. The actual competitive entry must come from a fitted ML predictor; **do not submit `vcc sample`** as the research baseline.

Official commands later, on RunPod (paths adapt to the actual data directory):

```bash
vcc prep predictions/validation_model.h5ad \
  -g /workspace/vcc-data/gene_names.csv \
  --perts /workspace/vcc-data/pert_counts.csv \
  -o predictions/validation_model.vcc --dry-run
vcc prep predictions/validation_model.h5ad \
  -g /workspace/vcc-data/gene_names.csv \
  --perts /workspace/vcc-data/pert_counts.csv \
  -o predictions/validation_model.vcc
# HUMAN ACTION ONLY, after reviewing gate artifacts and daily allowance:
vcc submit predictions/validation_model.vcc -m "trained baseline gate01" --wait
```

**Do not copy `vcc sample -p` to `vcc prep`:** `vcc prep` uses `--perts` for the target-list CSV. CLI uses `-g` for genes. If a command fails, inspect the installed tool's `--help` instead of guessing a flag.

---

## 3. Shared Cursor operating contract (append to every prompt if your agent loses context)

> This is a first-place-focused scientific competition with a strict ML-only rule. Arc clarified October 16: ML-driven inference-time retrieval is allowed (no manual challenge-specific curation), biologically coherent scorer-aware count decoding was approved, and PIE checkpoints/code may be used by noncommercial entrants. Keep `retrieval_mode=weights_only`, `pie_enabled=false`, `decoder_mode=distribution_faithful`, `ntc_mode=fit_and_sample` as tested, low-cost starting defaults, **not legal restrictions**. Optional W2-R/PIE require an audit of training data/model rights, fold-clean inputs, entrant category and measured improvement; no dataset or heldout response leakage. Data/raw, checkpoint files, tokens, H5AD/VCC artifacts and submission keys never go into Git or chat. Build a reproducible, test-first, **resource-capped** implementation; no dense full-matrix conversions. If files/datasets/URLs are unavailable, report a blocked prerequisite and implement tested adapters instead of fabricating results or downloading arbitrary mirrors. No silent edits to scorer code, official rules, sealed folds or permissions. Never submit or rent cloud compute without human approval. At the end output **(1) git SHA and diff summary (2) exact commands/tests executed and outcomes (3) data hashes/scale (4) peak RAM, duration, GPU-hours/cost if known (5) failures or blockers (6) explicit next step (7) `reports/steps/CNN.json` machine-readable report**. Commands purported to have run must have actual output. Default to one step per Cursor conversation or checkpoint commit.

Use the current roadmap at repo root for scientific constraints. If it is missing, stop and request that file; do not invent its details.

---

## 4. COPY/PASTE CURSOR PROMPTS

### C00 — Initialize reproducible project and hard compliance defaults

**Where:** Local M1 · **Estimated human effort:** 25–45 minutes · **Cloud:** $0

```text
Implement STEP C00 only: a clean, testable Python repository for ARC Virtual Cell Challenge 2026, following the supplied v2.4 roadmap. Assume Apple Silicon M1, 8 GB RAM, Python 3.11 or 3.12; prefer uv and ordinary pytest, ruff, numpy, scipy, pandas, anndata, h5py, scikit-learn, pyyaml; pin versions and record Python/OS architecture. Do not install PyTorch, large pretrained models, or CUDA deps locally.

Create pyproject.toml, uv.lock, .gitignore, README with local/cloud workflow, `src/vcc26` modular package and CLIs, `configs/compliance/permissions.yaml` with fully conservative default flags, `configs/runtime/{local,runpod}.yaml`, docs/data_provenance.md, docs/decision_log.md, docs/license_ledger.md, docs/organizer_questions.md, docs/threat_model.md, and empty structured reports folders. Respect official exact format: 18,533 genes, 300 targets x 3 contexts x 400 cells, raw nonnegative integer counts, sparse, no control rows. Context labels must come from phase manifest, not inferred alphabetically.

Create type-checked contracts `PredictionRequest`, `ResponsePrediction` and a `TrainingArtifactManifest`. Include input data origin and fold IDs. Train and inference processes must be separate with explicit source-label provenance. The default W1 inference must not read experimental response files, but a separately configured, organizer-approved W2-R predictor **may** read an audited **train-fold-only** donor-memory index via learned retrieval. Provide `check_permissions()` with fail-closed tests; test rejects unaudited PIE/noncommercial status, unlicensed donor memory, held-out/hidden response labels, manual response overrides, and literal NTC copying. Do not reject W2-R or authorized PIE merely for being enabled after the archived October 16 email and data-license checks pass. Write 10+ minimal unit tests (contracts, phase contexts, label order, gene lengths, flag refusal, deterministic seed, no leakage paths). Do NOT generate or download full datasets. Update README with exact `uv sync`, `uv run pytest`, `uv run ruff check .` commands. Return C00.json and a concise handoff.
```

**Pass gate:** tests green locally; permissions fail closed; no secret/big files tracked.

### C01 — Get and inspect real challenge inputs safely

**Where:** Local M1 · **Estimated effort:** 30–75 minutes · **Cloud:** $0

```text
Implement STEP C01 only using the actual `vcc` CLI and official downloaded validation controls. Read `vcc --version`, `vcc datasets list`, `vcc prep --help` and the official manifest before making assumptions. Respect the local 8GB RAM ceiling.

Create CLI `vcc26 inspect-controls --bundle PATH --out reports/controls_A_B_C.json` that validates the archive/CSV shape, provides hashes for all files, counts and gene order, and samples cells using anndata backed reads/CSR chunks; never load or densify an entire H5AD. Report per-context library-size quantiles, detected-gene quantiles, gene ID alignment, context labels, target count and sample sparsity. Include warnings if genes are duplicated, context metadata differs from archive manifest, or raw counts aren't integers.

Create `data/manifests/validation.json` with local source paths stored as configurable aliases, hash provenance, and stage=validation. Do not hard-code user-specific home paths in source. Implement phase-switch readiness for D/E/F with a different bundle and target panel; do NOT try to download final controls before October 22. Add 5+ tests using synthetic fixture files that preserve the official metadata shape. Write an on-disk compact control statistics cache instead of copying full controls into Git. Return C01.json including the actual official manifest excerpt and whether local memory limits were respected.
```

**Pass gate:** hashes/labels real; controls readable in backed/chunked mode; no giant Mac allocations.

### C01A — OPTIONAL data-priority audit for users with extracted controls already present

**Where:** Local 8-GB M1 · **Cost:** $0 · **When:** Run after C01, or right now if the official validation `context_A/B/C.h5ad`, `gene_names.csv`, `pert_counts.csv`, `manifest.json` are already extracted at `~/vcc-data`. This audit does **not** replace C01's full contract tests.

```text
Implement C01A only, working with ~/vcc-data/context_A.h5ad, context_B.h5ad, context_C.h5ad, gene_names.csv, pert_counts.csv and manifest.json. Read the roadmap v2.3 evidence update. Never load a full dense AnnData matrix: backed='r', small row blocks and sparse reductions. Compute and save reports/assay/controls_summary.json + controls_summary.csv per-context sample count, actual raw-count median and 10/25/75/90% library-depth quantiles, fraction zero and detected genes/cell on sampled or exact chunks (label approximation), measured-versus-missing genes, guide/ntc_id field detection and guide-stratified depth variation if such metadata exist, target panel count and exact official gene order. Do not assume 20k in every cell; do not infer context identity; do not guess missing guide data. Add tests for deterministic output, sparse-safe streaming and gene-order checks, update reports/steps/C01A.json with actual peak RSS/wall clock, hashes and missing fields. The end-of-step handoff must distinguish reported experimental metadata from independently measured control summaries. Do not train any model, rent cloud compute, submit, or copy raw cells into git.
```

**Pass:** Assay-control diagnostics committed (small redacted summaries only), no whole-matrix dense loads, any data/metadata ambiguities explicitly flagged. **Gate01:** useful evidence, not a blocker if control-guide labels are absent.

### C02 — Exercise model/data/decoder interfaces with TINY engineering fixtures

**Where:** Local M1 · **Estimated effort:** 60–90 minutes · **Cloud:** $0

```text
Implement STEP C02 only: a tiny end-to-end engineering fixture with 2 contexts, 2 targets, 40 genes, 10 synthetic controls per context, and 10 predicted cells per target. This is for automated tests, not an official submission.

Write a mock trained predictor (fit on synthetic perturbation labels; serialize the fitted coefficients) whose response varies by target AND context, and a fresh-sampling sparse count decoder using realistic nonnegative integers, coherent control-relative means and seeded random sampling. Build CSR chunk writer (chunk→disk shards→bounded-memory combination), strict obs fields `context` and `target_gene`, correct var axis, `eliminate_zeros`, zero/NaN/depth assertions, and total counts. Provide `vcc26 smoke --fixture tiny` end-to-end and test reproducibility by rerunning with the same seed.

Add a separate metadata-only `vcc26 validate-contract` with official gene/target panel from C01, but do NOT construct 360,000 model cells locally. Prove that train-time perturbation labels are not importable/reachable from inference code paths. Record sparse nnz and estimated full-matrix memory at measured fixture density; issue a warning instead of allocating on Mac. Only if memory permits, run a locally generated official `vcc sample` as a CLI smoke test; never claim it was trained or competitive. Return C02.json and the fixture's score-free health report.
```

**Pass gate:** full toy run/test reproducibility, untouched official raw-data contract.

### C03 — Prepare and validate a RunPod scientific worker

**Where:** Configure from Mac; execute inside RunPod · **Estimated effort:** 30–60 minutes · **Initial resource:** 1×24GB RTX 3090/4090; ≥64GB host RAM; ≥8 vCPU; 150–200GB persistent network volume

```text
Implement STEP C03 only: a reproducible Linux remote bootstrap for RunPod. Before doing anything that incurs cloud cost, produce the proposed machine resource bill (GPU/hour, CPU RAM, vCPU, storage/hour, projected total), ask owner to approve the actual pod and persistent storage in the RunPod UI, then proceed only after they provision it. Never create pods, pay, or expose credentials on your own.

Create scripts/bootstrap_runpod.sh (uv/Python/toolchain; torch CUDA only under optional group), scripts/remote_health.sh (GPU memory, RAM, disk, open-file limits, CPU, CUDA availability, git SHA, installed versions), and `scripts/sync_code.sh` or documented rsync/SSH approach for code+small artifacts only. All training data and checkpoints live on mounted `/workspace` or an explicitly configured mounted persistent volume, not an ephemeral folder. Ensure remote `vcc` CLI installation and secrets loaded from an environment variable only when submitting (not needed for training). Add quick `uv run pytest` and `vcc --help` health checks and write `reports/steps/C03.json`.

Include a watchdog/report on remaining disk/RAM and step runtime. Confirm that scripts stop after one workload instead of launching always-running notebook servers. Document how to stop pod, sync checkpoints before stop, and distinguish pod volume from portable network volume. Do not run large downloads or training in this step.
```

**Pass gate:** remote worker healthy, mounted storage persistent, price and capacity logged, user approval recorded.

### C04 — Obtain licensed public perturbation data and build leakage-proof folds

**Where:** RunPod · **Estimated effort:** 2–4 hours of coding plus download/extraction (variable) · **Use CPU+RAM; GPU unnecessary**

```text
Implement STEP C04 only: public CRISPRi training-data registry, efficient per-perturbation pseudobulk aggregation, and strict generalization folds. This is scientific data, not the secret A/B/C reference truth (which is unavailable). Check official datasets/licenses/download URLs before acquiring large files; show bytes and ask for human confirmation for downloads larger than 10GB. Start with two diverse public cell contexts from clearly licensed sources (e.g. CRISPRi K562 and RPE1 essential screens, if accessible/licensed) plus **a third completely held-out context**. A useful independent H1 evaluation option is `forrestsheldon/vcc2026-h1-benchmark` v0.2.0, but label it explicitly as a third-party development benchmark; its Arc 2025 H1 reference MUST NOT enter training when used for an unseen-context test.

Implement streaming/backed AnnData/RDS adapters; raw count metadata inspection; gene symbol mapping and missing-gene masks (unmeasured is NOT zero); per-target matched-control pseudobulk on CPM scale; logFC and detection rate; approximate DE targets only where reference methods can be justified, with method recorded. Save compact parquet/npz per-context response tables with hashes rather than persisting massive dense matrices. Preserve CRISPRi modality, guide strength (measured efficiency **or missing**), cell counts, 10x Flex versus other assay metadata, batch labels, quality metrics. Source roles: Replogle/Nadig CRISPRi for response labels; Jiang for transfer across contexts; 2025 VCC H1 for **10x Flex technical calibration / secondary response supervision**; Tahoe-100M and scBaseCount OPTIONAL for future cell-state pretraining only, not primary CRISPRi training labels. Record `source_assay`, `guide_id`, `knockdown_efficiency_observed_or_null`, `median_umi`, `cell_count`, `control_method`, `modalities_combined=false` by default. Do not infer or manufacture guide efficiencies for target contexts. Use the cheapest legal processed subsets sufficient for 2+ training contexts and one held-out context before scaling downloads. Compute holdout fold manifests based on **entire cell contexts** and also context+target holdout. NO random cell train/test split. Freeze a sealed fold not inspected by agents until final selection; first gate uses development folds only. Never train on the exact experimental reference used by an independent test. Validate a minimal 3-context prototype; if data not available, mark the scientific gate BLOCKED, do not fake a scientific test.

Also inventory `https://github.com/xinyizhanglab/perturbation-decomposition`: exact commit, MIT code license (independently verify), per-asset data/DepMap rights, processed file existence/size, sample/target-context overlap with our Replogle/Nadig sources, saved prediction contamination, and whether clean CRISPRi folds can be reconstructed from permitted data. Record `reports/mol_z_dataset_audit.json` and status `READY / DEFER / BLOCKED`. Do not assume the paper's 10-minute **within-CL** CPU Ridge timing applies to cross-CL evaluation. This source inventory is part of C04; executing the optional reproducer C04R is NOT required to pass C04.

In addition, write `reports/feature_coverage.csv` with target-functional-feature availability, provenance, license, target join rate, and overlap of novel-target families. Document how many training/development/sealed contexts truly exist; mark sealed independent confirmation unavailable if fewer than 4 usable contexts. Register gene-family-blocked never-trained-target folds when possible and freeze any response-program projection using train-only data. Write `reports/data_coverage.csv`, `reports/folds.json`, dataset hashes/licenses, per-fold target overlap, missing-gene rates and C04.json. Stop and flag any license ambiguity; **only the optional trained W2-R branch** may read a licensed public perturbation-response memory index in inference. All held-out response labels remain excluded by fold. Default W1 and decoder remain independent of experimental label files.
```

**Pass gate:** ≥2 training contexts and ≥1 honest held-out context if resources permit; explicit test coverage/limitations, real measured-response labels only on training side.

### C04R — OPTIONAL Molina–Zhang Ridge reproduction (must not delay C05/C06)

**Where:** local M1 CPU if a memory-safe, compact processed subset fits 8 GB; otherwise RunPod **CPU/RAM**, GPU not required for first Ridge · **Timebox:** 60–90 minutes engineering, excluding slow data acquisition · **Prerequisite:** C04 license/provenance/overlap audit `READY`; skip with `DEFER` if first submission at risk.

```text
Implement optional STEP C04R only. Reproduce one authorized Molina–Zhang processed-data Ridge baseline from the original repository, pinning exact upstream commit, environment and data hashes. Verify repo code license and separately verify processed-data/DepMap rights. Do not manually splice paper results into final predictions; only an separately audited ML-driven W2-R public training-memory index may access source response summaries at inference. Record command, dataset, target/context split, wall-clock/RAM and the original metric label ('pref' or 'std_r'); do not rename this to official VCC PDS. Then register how a FRESH training run will be retrained on OUR C04 leave-context-out and globally held-out target splits, including train-only response-template/PCA and gene feature mappings. Do not reselect the author's original held-out contexts using their saved predictions and call the result independent. If the reproduction fails or the timebox expires, write a concise BLOCKED/DEFERRED report with exact reason and resume C05 unchanged. Output reports/steps/C04R.json and reports/mol_z_reproduction.md.
```

**Pass gate (optional):** reproducible source baseline and a fold-clean retraining plan, or documented deferral; never a C05 blocker.

### C05 — Train a REAL, minimal baseline and scientifically test it

**Where:** RunPod · **Estimated effort:** 2–4 hours · **GPU optional; use CPU for initial ridge/SVD unless a measured benefit**

```text
Implement STEP C05 only: the smallest scientifically serious baseline trained on real CRISPRi responses from C04, and its ablations. Use the fixed official gene mapping and training-only folds. Define effects relative to matched unperturbed controls on one internally consistent CPM/logFC scale; never treat missing targets/genes as zeros.

Ablations: B0 no-effect target-aware engineering control (offline only), B1 learned global effect prior conditioned on target features, B2 regularized target-specific signatures with fallback for unseen target, B3 low-rank SVD/ridge mapping from learned generic gene/target/context features to perturbation-response residuals. Default W1 inference uses target features, official/context controls and learned weights. **An organizer-approved separate W2-R experiment may additionally retrieve licensed public TRAIN-FOLD donor perturbation-response summaries through a trained ML predictor**; keep donor response lookup completely disabled for W1 versus W2-R ablations. Fit learning/regularization on training folds, then evaluate on an untouched development context and separate unseen-target slice. Report all six official-style metrics where the held-out reference + anchors permit; otherwise report explicitly named raw/surrogate metrics and mark unavailable scores NA. If using third-party H1 benchmark, run it exactly and record its version and constraints, not as a 2026 public score.

Minimum features: context pseudobulk and library/detection stats, target baseline expression and stable target annotations (only licensed features). Distinguish a target ID memorization model from a genuine unseen-target model. Output a serialized model with a strict inference signature and architecture/seed/provenance hash. Compute per-context/per-target metrics, effect-size sign accuracy, expression loss, target-ranking cosine, coverage, wall time and RAM. Stratify failure clusters by training assay (Flex versus non-Flex), CRISPRi modality, target baseline-expression bin, and measured guide efficiency where available; mark missing strata NA. Timeboxed conditional scout experiment: if licensed, joined target-function embeddings are already ready and C05 mainline is green, train a separate primal ridge predictor of training-fold response-program coefficients using target functional vectors plus NTC context features. Compare with B3 using exactly the same data/folds/decoder; include a shuffled target-feature placebo. Log separately whether the diagnostic target identity (PDS proxy, response-residual cosine) is present versus only generic/global mean prediction. If feature join or training will jeopardize the October 18 entry, defer this H-ID branch to Oct 19–21 without marking it failed. Reserve a preregistered **Gate 02** comparison of default B3 versus a learned efficacy-conditioned head (strong-knockdown selection prior, trained only on public labels). Do NOT force all downstream effects upward or hardcode an 80% target suppression; target transcript is not scored and no Arc per-target efficiency labels are provided. If C04 audit/optional C04R indicates fit and data are available within this gate, also benchmark freshly trained Molina–Zhang-style response-aligned Ridge (`H-MZ`) and optional small MLP against W1/B3, direct H-ID Ridge and shuffled-feature placebo, on precisely the same held-out context / never-trained-target folds and decoder. Author-supplied fitted predictions are for regression tests only, not cross-context validation claims. Calculate template-removed response Pearson with a template fitted on TRAIN data, target retrieval/inverse-rank and effect-weighted loss in the held-out evaluator (never feed held-out true-DE weights or labels to the predictor). Save reports/experiments/signal_diagnostics.csv with per-fold sample size and `official_metric=false`. Distinguish these diagnostics from Arc's exact six metrics and any 300-target PDS. If unavailable or slow, defer H-MZ to Gate 02 rather than sacrifice the full A/B/C pipeline. Bootstrap by target, not by individual cells; report uncertainty even if weak. Return `reports/experiments/W0_baselines.csv`, `reports/experiments/W0_folds.json`, trained checkpoint and C05.json; keep bad results visible.
```

**Pass gate:** real measured-data-trained checkpoint, genuinely independent held-out evaluation or explicit scientific block, clear ablation table and reproducible model.

### C06 — Real fresh count decoder and FULL validation `.vcc` packaging

**Where:** RunPod · **Estimated effort:** 2–4 hours · **GPU usually unnecessary; CPU/RAM/SSD critical**

```text
Implement STEP C06 only: construct the full A/B/C submission from C05's fitted prediction model, using supplied NTC/control-derived statistics plus a frozen learned biological prediction (which may come from W1, or optionally from an audited W2-R ML predictor that accesses only licensed public TRAIN-FOLD donor response memory). The **decoder** itself must not access donor response files or experimental target labels. Generate genuinely new 400 raw-count cells for each of 300 perturbations in each of 3 original validation contexts (360,000 total; 18,533 official genes). Use a calibrated negative-binomial or multinomial/Poisson-gamma mechanism with control-derived **empirical per-context library-size distribution**, mean response constraints, zero/detection distributions, gene-level dispersion, optional `ntc_id`/guide-level technical variability where observed, and optional low-rank shared programs; **10x Flex technical matching is a testable decoder requirement**. Arc reported ~20k median UMIs and ≥80% median on-target suppression for curated perturbations, but DO NOT set every cell depth to 20k, apply an 80% downstream response multiplier or invent hidden per-target efficiency. Compare generic and NTC-calibrated decoder on held-out measured data where available; distinguish a quick robust Tier-1 generator from speculative exact metric inversion. Do not force arbitrary Wilcoxon p-values, clone unchanged controls, or tune target-by-target after seeing held-out scores. Set a fixed seeded generator and record training/decoder params.

Write sparse CSR **chunks** or shards to persistent disk with deterministic order and correct `obs`/`var`. Avoid whole dense gene×cells allocation. Assemble disk-backed or memory-bounded H5AD; use `vcc prep --dry-run` then actual `vcc prep` with official `gene_names.csv` and `pert_counts.csv`. Detect if nnz caps, depth cap, or memory constraints require changing generation. Record max/median cell depth, number of nonzeros, per-gene means, LFC coherence error between predictions and generated counts, dispersion/detection-rate checks, file size/SHA256, VCC version and prep logs.

Use exact context labels read from manifest. Construct and test 3 targets×2 contexts scaled mode first before 900 target/context jobs. Make command resumeable with per-target shard manifest; continue after interruption without resampling already finished shards. Package the full submission only after green tests. Return `predictions/validation_model.vcc`, SHA, report on human-readable QA, and C06.json. NEVER call `vcc submit` in this step.
```

**Pass gate:** official `vcc prep` accepts full model-generated `.vcc`; all constraints and hash/QA checks pass; no forbidden inference-time inputs.

### C07 — Offline benchmark, optional PUBLIC submission, and report aggregation

**Where:** RunPod · **Estimated effort:** 1–3 hours · **CPU+RAM; no dedicated GPU training requirement**

```text
Implement STEP C07 only: reproducible scientific + official validation diagnostics to support Frontier Gate 01. Execute all completed C05 model and decoder variants on the frozen *development* holdout(s) with the exact benchmark version and reference anchor set where available. If using `vcc-h1` v0.2.0, verify that the evaluation H1 experimental outcomes were not accessed for model fitting, manual tuning or target-specific correction. Report six component scores and aggregate for each experimental condition **only where exact official reference panel, 300-target ranking and scaling anchors exist**; otherwise name the proxy and report raw/scaled components separately. Compare B1, B2, B3, optional H-ID and no-effect baselines on the SAME heldout targets, folds and decoding settings; hold the decoder fixed for Stage-A comparisons. EXPR is one panel-wide ratio and must be recomputed for each resampled perturbation panel, not averaged per target. Count decoder quality independently (did it corrupt good response estimates?). Include per-context NTC vs synthetic quantile tables for cell library depth, genes detected, sparsity, zero fraction, dispersion and guide-level variation (if available); compare predicted vs realized expression effects. Explicitly report 'approx 20,000 UMI reference target' as metadata, NOT a requirement for constant depths or as evidence of biological correctness. Add a mismatch report across CRISPRi source data vs the Flex reference assay, and note where held-out real Flex perturbation labels were unavailable. Add template-removed correlation (`pref`-style with TRAIN-derived template), per-perturbation inverse rank/retrieval, and effect-weighted error computed only by the evaluation stage. Report H-MZ status and compare on identical holdout targets/contexts, decoder, fixed seeds; any difference between offline signal-sensitive diagnostics and official metrics is itself a decision signal, not a reason to redefine the official objective. If full official scaled metric evaluation unavailable, report NA and use exact raw metric names; never invent official equivalence.

Verify that `vcc prep` passed and hashes exist. Now STOP and request explicit human permission to spend one A/B/C leaderboard submission. Explain current model validation status, remaining daily submission allowance, and its uncertainty. Only if owner approves: use `vcc submit predictions/validation_model.vcc -m "trained baseline gate01" --wait`; capture returned entry ID, overall/individual six scores, timestamp, partition/panel, and full `vcc status --json`. Otherwise mark PUBLIC_SCORE_NOT_COLLECTED, continue with offline gate.

Output `reports/gate01/metrics.csv`, `reports/gate01/public_submission.json` (if approved), `reports/gate01/decoder_checks.json`, `reports/gate01/failure_clusters.json`, `reports/gate01/compute.csv`, `reports/gate01/provenance.json` and C07.json. Redact API keys/paths containing secrets. If public submit differs from offline result, do not misinterpret scores as equal: labels, panels, cell lines and anchors differ.
```

**Pass gate:** either official validation score plus offline evidence, or defensible offline-only evidence with explicit public-score missing status; reproducibility and compliance documented.

### C08 — Standardize the packet for the frontier decision gate

**Where:** Local M1 · **Estimated effort:** 30–45 minutes · **Cloud:** $0

```text
Implement STEP C08 only: make the first frontier-model decision packet from C00..C07 in strictly read-only fashion. Add `vcc26 build-gate-packet --gate 01 --out reports/gate01/GATE01_PACKET.md`. Consume step JSON artifacts, official submission evidence, scientific metric panels, fold manifests, cost reports, and data provenance. Do not fabricate missing files or label an engineering fixture as biological evidence.

Packet sections: (0) v2.6 dataset/paper and scout-synthesis evidence audit and assay-control summary: CRISPRi sources, Jiang whole-context fold coverage, H1 Flex-calibration availability, empirical Arc NTC library-depth/detection/dispersion and `ntc_id` QC, assay-mismatch risk, missing knockdown-efficiency labels, and measured-versus-assumed metadata; (1) goal/deadlines and compliance permissions, (2) current champion with version/hash and model, (3) actual official A/B/C public score if available, (4) offline H1 and multi-context OOD development metrics by all six components with labels and fold size, (5) ablation and baseline comparisons including uncertainty plus target-identity/PDS proxy with exact panel size, available H-ID shuffled-feature controls and H-CAL calibration prerequisites, (6) decoder loss/coherence, (7) top three error clusters with at least five concrete example targets where measured data permit, (8) resource/cost profile, (9) list of untested assumptions and blockers, (10) EXACTLY three next experiment choices each with estimated engineering hours/GPU cost, expected metric mechanism and falsifying result, (11) decision fields KEEP / KILL / PIVOT / RE-TEST (unfilled for GPT), (12) explicit paths to proof. Produce `GATE01_PACKET.json` with same data. Record `H-MZ` status (reproduced/retrained/deferred/blocked), source commit and provenance, context+target holdout results, and disagreements between template-removed diagnostics and official scores. Do not mistake saved paper predictions for independent model evidence. If dataset holdout size inadequate, flag scientific decision UNDERPOWERED rather than claim confidence.

Prepare two versions for sharing: `GATE01_PACKET.md` and `GATE01_PACKET_REDACTED.md` with private identifiers/API keys removed. Commit the redacted report and corresponding small logs; do not commit checkpoints, raw data or VCC files. Return C08.json and ready-to-paste links/filenames.
```

**Pass gate:** reproducible evidence packet, source paths, explicit missing evidence, ready for independent frontier adjudication.

---

## 5. CHATGPT FRONTIER RESEARCH PROMPTS

Run the scouts **before** seeing the experiment results (independent first passes). Run adjudication **after** C08. Provide the actual source files by upload/paste, not an agent's flattering summary. The frontier models must browse primary sources when current evidence matters and distinguish research idea from experimental proof.

### GPT-SCOUT-A — Exploit the highest-probability generalization mechanism

```text
You are independent Principal Scientist A for my solo entry into ARC Virtual Cell Challenge 2026. Goal: maximize the probability of HIGHEST VALIDATED FINAL SCORE on unseen D/E/F contexts, using a legally defensible ML model. Today is [DATE]. Review the attached v2.4 roadmap, official rules, scorer specification, and data contracts. Do not assume our decomposition architecture is optimal.

FIRST perform source-backed research in public scientific papers/code (prefer 2025–2026, include highly relevant older work) on: CRISPRi cross-context transfer, response decomposition and shrinkage, gene-identity generalization, cell foundation model OOD failures, and gene-response/significance calibration. Distinguish full-text inspected vs abstract-only and sources too uncertain to rely on. Include adjacent approaches if grounded in a plausible biological mechanism. Propose exactly 3 competing falsifiable hypotheses and the fastest *independent holdout experiment* for each, with required data, expected impact on which of six official metrics, possible failure modes, compute/engineering budget and likelihood of being a false positive due to leakage or metric overfitting. Include ONE approach that could displace the current default, not just improve it. Rank by expected useful evidence per 4 hours of work, not novelty or rhetoric. DO NOT write or execute code, read secret truth, or decide to submit. Return a compact memo `SCOUT_A.md` with source links and 3 registered candidate experiments.
```

### GPT-SCOUT-B — Blind adversarial unconventional research

```text
You are independent Principal Scientist B. You have NOT seen Scientist A's recommendations; remain blind to their conclusions. Goal: beat established VCC 2026 contestants on final D/E/F using valid ML predictions from controls + learned public training. Independently read the ARC VCC 2026 rules/scorer and our v2.4 roadmap but challenge every default assumption.

Find cross-field ideas that may outperform decomposition or improve true OOD transfer: empirical Bayes / hierarchical multi-task learning, causal domain invariance and distributionally robust optimization, target-gene functional embedding, nonparametric donor transfer distilled to weights, gene-program factorization, rank-preserving calibrated generative models, optimal transport, and other empirically testable approaches. Favor *unusual but cheap* decisive tests that can beat a conventional huge transformer. Report 3 independent, substantially different hypotheses with a falsification experiment, stage-A biological prediction benefit, stage-B count effects, precise scorer metrics helped/hurt, license/rules risk, required data, wall-clock cost, and fail criterion. Explicitly say if a tempting idea cannot be tested by our October 18 gate. Do not view or use Scout A's memo. Output `SCOUT_B.md` and cite primary sources.
```

### GPT-DATA-PRIORITY — Supplement to independent scouts (use with C01A + C04 evidence)

```text
You are a frontier-model scientific advisor optimizing the validated final Arc VCC 2026 score, not aesthetics. Run this ONCE after C01A and C04 are both available. Read the v2.7 October 16 organizer clarification and October 15 Molina–Zhang/Miller patch, October 14 paper/data and scout-synthesis updates, SCOUT_A.md, SCOUT_B.md, C01A assay-controls report and C04 dataset registry. Distinguish literature facts from actual local test evidence (we do NOT yet have C05 predictions). Audit whether training datasets provide genuine CRISPRi response supervision, at least one honest whole-context holdout, a never-trained-target/family-block holdout, licensed/joinable target coessentiality/complex/regulon features, and relevant Flex raw-cell control statistics. Prioritize data and implementation prerequisites for three CONDITIONAL cheap tests: (1) H-ID direct functional-feature ridge with shuffled-feature control, (2) H-CAL magnitude/responder/EB sign calibration, and (3) H-DIST NB-vs-copula decoder diagnostic; consider observed-efficiency conditioning as an additional branch only if genuine training labels support it. Identify which tests are ready, blocked, or deferred, and exactly which dataset or feature acquisition has the highest expected information value. Do not choose the model architecture without C05/C07 outcomes. Efficacy and 20k depth are experiment-level properties, not oracle labels or constants; do not fabricate hidden cell-line IDs. Specifically examine the author-maintained Molina–Zhang benchmark (processed four-CRISPRi-context pseudobulk/DepMap, Ridge/MLP, saved outputs): verify file access and *separate* rights for code/processed data/DepMap; exact overlap and deduplication with our training/evaluation sources; and whether a fold-clean H-MZ CPU Ridge challenger can be compared in C05 without delaying our first submission. If ready, propose a minimal source-pinned and testable C04R reproduction and C05 retraining comparison, with 60–90-minute engineering timebox. If not ready, mark DEFER/BLOCKED rather than demanding huge downloads. Recommend template-removed response correlation, target-retrieval diagnostics and effect-weighted loss as secondary held-out evaluator-only diagnostics; never use truth-dependent DE weights or held-out response templates as predictor inputs. Treat measured-context intervention ladder k>0 as unavailable in final Arc D/E/F. Return source-backed claim ledger, rights/availability audit, metric effects, estimated human/compute cost, falsifiers, and the next one or two *data acquisition* actions. Do not alter held-out folds. **OCT 16 ORGANIZER RESPONSE SUPERSEDES OLD PERMISSION ASSUMPTIONS:** Inference-time experimental response retrieval is permitted when ML-driven rather than manual challenge-specific curation; coherent statistical decoder/scorer calibration was explicitly approved; PIE code/checkpoints may be used by noncommercial entrants, with a license needed for commercial entrants. Review C04 donor_response_memory_manifest and pie_readiness artifacts, and provide RUN/DEFER/BLOCKED for (i) trained W2-R memory + context transfer vs weights-only, (ii) actual PIE checkpoint with anonymized-context input and authorized entrant status, and (iii) scorer-calibrated count decoder. Compare these additions to H-MZ/H-ID by **expected OOD six-metric gain per engineering hour**; do not require all of them before C05 or assume approval implies model quality.
```

### GPT-GATE01 — Scientific adjudicator (this is the main decision prompt)

```text
You are the independent scientific adjudicator, acting as a skeptical first-place competition research director. The objective is MAXIMIZING PROBABILITY OF FIRST PLACE ON ARC VCC 2026 FINAL HIDDEN D/E/F, with compliance and scientific validity as hard constraints. You must not advocate an architecture merely because our team built it. You cannot directly improve the measured results; your task is to choose the fastest next experiment using actual evidence. We have approximately [REMAINING DAYS] days, discretionary budget [USD], and [HUMAN HOURS] human hours; our development platform is M1/8GB Mac plus on-demand RunPod.

Inputs attached, all mandatory if available: (1) v2.7 roadmap and Oct 16 organizer email, (2) official challenge rules/scorer specs, (3) GATE01_PACKET_REDACTED.md and GATE01_PACKET.json, (4) C05/C06/C07 step logs, (5) offline metrics.csv and all six component panels by context, (6) actual official A/B/C `vcc status --json` if a submission was made, (7) SCOUT_A.md and SCOUT_B.md, (8) raw error examples, fold/provenance/decoder logs, (9) permissions/license ledger. If missing, explicitly say so and lower confidence; never fabricate numbers.

Process:
A. AUDIT. Verify which measurements are observed, which are synthetic, which are public H1 development numbers, and which are genuine A/B/C leaderboard results. Ensure H1 or any independent heldout outcome was not included in training. Check uncertainty over perturbation targets, assay/context confounding, missing gene masks, target overlap and decoder biological coherence. Do not interpret a raw metric as a scaled official score. Respect the organizer's October 16 written permission for trained inference-time retrieval, coherent statistical decoding, and noncommercial PIE use. Instead flag **manual challenge-specific experimental curation**, source-license violations, novel-target/held-out-context leakage, PIE use outside authorized entrant scope, and statistical fabrication.
B. DIAGNOSE. Break down current champion versus each B0–B3 ablation on all six score components, contexts and target subclasses. Identify top 3 mechanisms underlying failure (with evidence and competing explanations). Distinguish data/implementation bugs from scientific model weaknesses. Determine whether improving the decoder or response predictor has greater likely leverage.
C. COMPETE. Critique Scout A and Scout B independently, plus at least one counterhypothesis that neither proposed. Build a shortlist of exactly 3 experiments. For each: precise train/validation inputs, experiment vs control, falsifying outcome, primary metric, total-score expectation as a qualitative hypothesis not invented numerical promise, engineering/GPU cost, permission risk, risk of overfitting, expected info gain, and value on D/E/F transfer.
D. DECIDE. Return ONE primary decision KEEP / KILL / PIVOT / RE-TEST for current architecture. Select ONE concrete experiment to execute next and ONE backup experiment, with a hard stop-loss. If existing evidence is insufficient, choose the smallest experiment to make it sufficient, not a sweeping architecture rewrite. Maintain a frozen valid submission mainline. Explain why other experiments are deferred.
E. PRODUCE EXECUTION. Give a ready-to-paste Cursor prompt for the chosen next experiment that names exact existing repo files, new files, train/dev fold controls, evaluation scripts, resources (local vs RunPod), max GPU-hours, and mandatory machine-readable return artifacts. Do not authorize actual submission or new expenditure without owner approval.

Output exactly these headings: EVIDENCE QUALITY; SCORE AND ERROR DIAGNOSIS; RULES AND LEAKAGE AUDIT; CANDIDATE EXPERIMENTS (3); DECISION; CHOSEN CURSOR PROMPT; STOP/GO THRESHOLDS; BUDGET; WHAT CHANGES MY MIND. Label factual statements [OBSERVED], cross-result reasoning [DEDUCTION], unverified proposals [HYPOTHESIS], and genuine uncertainties [UNKNOWN]. Finish with confidence low/medium/high and why.
```

### GPT-GATE01-CRITIC — A second adversarial check on adjudicator

```text
You are a skeptical ML evaluator, not a brainstorming assistant. Audit the attached GATE01_PACKET (with underlying raw results), Scout A/B memos, and the primary GPT-GATE01 decision. Look for: hidden data contamination, context leakage, held-out target memorization, metric misinterpretation, underpowered claims, selection on the leaderboard, decoder score manipulation, incorrect gene matching, cost omission, and scientific overconfidence. Identify the ONE strongest reason the proposed experiment may be wrong and ONE cheaper test that would detect it. Propose KEEP, REVISE, or REJECT on the *experiment design*, not on the person; do not request new data that cannot be obtained before the deadline. Output a concise audit and corrected Cursor prompt if changes are mandatory.
```

---

## 6. Gate 01 decision policy and fallbacks

**First gate goal, October 18:** Have a reproducible model-generated official A/B/C validation package and, ideally, one legitimate public score; **also** have an honest offline readout on the model's behavior in a held-out public biological context. Decide next research direction, not declare victory. If two source datasets aren't ready, promote *engineering only*, not scientific generalization claims.

- **Route 1 — format/error failure:** Fix encoder/gene axis/normalization/decoder, do **not** pursue novel biology until a legitimate full `.vcc` passes `prep` and relevant tests.
- **Route 2 — generally weak target discrimination/PDS:** Next experiment W1 low-rank target-specific signatures and/or learned target features; falsify against global-template and target-only baselines on context holdout.
- **Route 3 — signatures transfer but context calibration fails:** Next experiment compare W2 weight-only context routing vs newly permitted trained W2-R donor-response retrieval, plus empirical-Bayes shrinkage; fold-clean donors and recipient controls only.
- **Route 4 — mean profiles strong, DE and LFC poor:** Next experiment uncertainty-aware calibration W5 and decoder fidelity checks W6, with no arbitrary independent significance forcing.
- **Route 5 — target-OOD collapses while known-target works:** Next experiment W3 biological embedding/features and truly held-out target evaluation; W2-R must use W1/H-ID fallback on targets with no allowed measured donor response.
- **Route 6 — test too small or biologically contaminated:** Acquire one more licensed context or hold out a fully unexposed dataset; refuse to interpret a favorable leaderboard result as proof of transfer.

**Stop-loss:** One main experiment at a time; cap speculative branches to the cheaper of 4 wall-clock hours or 3 paid GPU-hours without owner override. Preserve champion checkpoint and complete packaging. Promotion after Gate 01 requires replicated public OOD improvement, not just a visually attractive scatter plot or one leaderboard submission.

**If RunPod isn't ready:** Complete C00–C02 and write C04/C05 adapters with tiny licensed fixture data; do NOT generate the full 360k cells on the 8GB Mac and risk repeated OOM. Rent a machine with RAM only when executing the actual data/extraction/training/packaging sequence.

**If experimental data downloading is the bottleneck:** Prioritize one high-quality processed pseudobulk corpus + a genuinely separate held-out context, and record limited coverage. Do not silently broaden to wrong perturbation modality or random-cell splits. The entire pipeline must still have a *trained target-aware model* before describing it as the research baseline.

**If no official submission is possible by Gate 01:** Continue the permission-agnostic baseline and execute a packaging repair sprint; all other research stays optional. The first submission deadline in the roadmap (Oct 18) is a *self-imposed milestone*, not Arc's final deadline.

---

## 7. Reference URLs (checked October 14, 2026)

**New official data-method basis:** [2026 data page](https://virtualcellchallenge.org/app/datasets) (authenticated JS page; inspect manually if inaccessible to text fetch); [2026 *Cell* commentary](https://doi.org/10.1016/j.cell.2026.08.004); [Arc behind-the-data Oct 1](https://arcinstitute.org/news/behind-the-data-virtual-cell-challenge-2026); [Arc 2026 overview](https://arcinstitute.org/news/virtual-cell-challenge-2026). The paper documents zero-shot across independent contexts, the assay and six-metric benchmark; the assay article documents selection threshold, deep sequencing and consistent collection. Treat them as sources on *the task*, not leaked response data.


- Official site: https://virtualcellchallenge.org/
- Official rules: https://virtualcellchallenge.org/rules
- VCC CLI guide and real commands: https://vcc-cli-wiki.virtualcellchallenge.org/
- CLI reference: https://vcc-cli-wiki.virtualcellchallenge.org/cli-reference
- Official scorer source: https://github.com/ArcInstitute/cell-eval2
- Official metrics: https://github.com/ArcInstitute/cell-eval2/blob/main/docs/vcc2026_metrics/vcc2026-metrics.md
- H1 development benchmark (third party): https://github.com/forrestsheldon/vcc2026-h1-benchmark — v0.2.0; **not** a hidden-2026 test or official score
- RunPod prices: https://www.runpod.io/pricing
- RunPod persistence and restart: https://docs.runpod.io/pods/troubleshooting/zero-gpus

**Final reminder:** Most of the work through Gate 01 is **memory/data engineering**, not large-model training. Pay for RAM+CPU when the artifacts get large; pay for faster GPU only after profiling shows the actual model benefits. Decisions are made by independently verified experiments; frontier GPTs steer scientific direction but are not a substitute for evidence.
