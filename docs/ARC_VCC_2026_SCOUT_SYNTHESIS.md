# ARC VCC 2026 — Scout A/B Independent Synthesis and Pre-Gate Research Triage

**Date:** 2026-10-14  
**Decision:** keep working VCC submission mainline; retain W1 as frozen incumbent; register functional-feature regression as independent candidate displacer.  
**Evidence level:** source-backed hypotheses from two blind-to-each-other scout reports; no measured local experiment or hidden challenge score in these reports.  
**Inputs:** `SCOUT_A(1).md`, `SCOUT_B(1).md`, master roadmap v2.3, runbook v1.1, official Arc scoring source.

## Independent convergence vs disagreement

**Convergence:** Both scouts insist that target-specific effect geometry is not established by high correlations of post-perturbation expression, and both propose a trained mapping from gene-function priors into measured CRISPRi response space. This is plausible under the score's PDS metric, which compares every predicted perturbation with all real effects after excluding all panel target genes. Both recommend small models before large foundation models, whole-context plus never-trained-target splits, response-data-free inference, and DE confidence/coverage calibration.

**Disagreement:** Scout A leads with amplitude/responder calibration because it is cheap once W1 has a real signal. Scout B prioritizes functional ridge because it can **displace** W1 and recover target identity. Resolve empirically from W1 diagnostics, not by choosing a scientist: identity absent -> H-ID; identity present but calibration/DE poor -> H-CAL; biology good but generated-cell realization poor -> H-DIST.

**Distinct B insight:** count heterogeneity/zero inflation and program co-variation may change single-cell Wilcoxon results at fixed Stage-A means. Treat B3 copula/factor transport as decoder-only, conditioned on a demonstrably inadequate simpler sampler. **Distinct A insight:** a generic amplitude rescale cannot repair cosine PDS identity rankings, while target-aligned residual modeling plausibly could. **Distinct A architecture challenge:** joint target×context supervised tabular regression can replace an additive decomposition if cheap ridge fails.

## Priority decision matrix

| Rank | ID | Smallest credible test | When | Reason to stop |
|---|---|---|---|---|
| 0 | Baseline/scorer/folds | C04–C08 produce trained W1, supported offline evidence, full `vcc prep` valid | Immediately | Never stop until valid deliverable; if data unavailable flag blocker |
| 1 (conditional) | **H-ID** | Licensed target-function vectors -> training-only response-program ridge, direct (not residual W1 input), shuffled-vector placebo, never-trained-gene & whole-context holdouts, same count sampler | If feature joins ready and identity signal weak; else Oct 19–21 | No advantage beyond shuffled features or no transfer after panel gene exclusions |
| 1 (conditional) | **H-CAL** | Freeze W1 and count sampler; compare no calibration, scalar magnitude, EB magnitude/sign-responder calibration fitted in *inner source folds* | If target discrimination exists but magnitude/sign confidence/DE yield poor | No aggregate gain, or reduced true DE yield / PDS collapse |
| 2 | **H-DIST** | Freeze Stage A, sample equal-count NB vs trained latent-factor/copula at same means, seeds and controls; compare genuine held-out Wilcoxon diagnostics | After C06 and only if realization loss material | No measurable biological holdout JAC/REACH gain; mismatch in realized CPM/dispersion |
| 3 | Direct conditional tabular model | Small CatBoost/MLP gene-program predictor on same source rows and features | After evidence H-ID/H-CAL cannot explain main error | Overfit, contamination, no clean OOD improvement |

## Change requests to engineering

**C04:** data/provenance table must include `source_context_id`, `dataset`, `modality`, `assay`, `n_targets`, `n_controls`, `guide_id`, `gene_axis`, `source_licence`, `embedding_source_license`, `target_family`, `target_feature_join_rate`. Freeze preprocessed train-only response bases and never-trained-target splits. If 2 train + 1 development + 1 sealed unavailable, disclose shortage; no fake sealed-confirmation claim.

**C05:** fit B0–B3 as planned; record PDS identity proxy with explicit number of targets, delta-cosine, sign rank, calibrated DE yield, response-program residual recovery. If C04 feature joining ready, timebox independent primal ridge and randomized-target-feature null on the exact same folds, train-only response projection and decoder. Never silently select features or rank on held-out outcomes.

**C06:** fix Stage B for comparisons of Stage A. Match empirical target-context NTC count depth; emit genuinely new nonnegative integer counts, realistic dispersion and detection. Report Stage-A expected means/LFC vs Stage-B realized means/LFC and actual Wilcoxon DE. Do not force significance by synthetic rank/mean contradictions.

**C07:** if training holdout is a subset (<300 targets) or real biological anchors are unavailable, call it an *explicit proxy*; official PDS is 300-way. EXPR is panel-level, not a mean over independent targets. Keep raw-vs-scaled metric labels separate and report all target gene exclusions.

**C08 / frontier review:** attach A/B plus measured reports; record which scientist predicted each failure. Adjudicator chooses only after checking exact data-licence rights, feature ready state, PDS identity signal, DE calibration failure and decoder realization loss.

## Research and rules risk ledger

- **Causal status:** coessentiality/STRING/protein-complex/GO features are plausible *predictive priors*, not ground-truth CRISPRi causal labels. Random-feature placebo is mandatory.
- **Context identity:** infer only supplied controls into learned context features; no presumed names for A–F.
- **External model checkpoints:** PIE and other restrictive checkpoints stay disabled until expressly authorized for prize use. Check licenses for datasets and embedding weights separately from article/code licenses.
- **Experimental response retrieval:** public perturbational results may supervise training; default inference reads frozen weights and non-response target metadata only. Await Arc's already-requested clarification before direct response-memory inference.
- **Official score target:** all six metrics, per-context aggregated and rescaled, not merely post-state correlation or an unofficial subset metric.
- **Promotion criteria:** provisional +0.015 fully comparable scaled aggregate with positive lower 90% target-block bootstrap bound; no context delta worse than -0.02, diagnose individual metric drop below -0.05. These are **our engineering criteria**, not organizer minimums. When only partial target panels or one independent context exist, do not claim sealed replication.

## Primary materials and verification

- [Official VCC 2026 metrics](https://github.com/ArcInstitute/cell-eval2/blob/main/docs/vcc2026_metrics/vcc2026-metrics.md) — score maths, full-panel rank and gene exclusions.
- [Ahlmann-Eltze, Huber & Anders, *Nature Methods* (2025)](https://www.nature.com/articles/s41592-025-02772-6) — linear baselines often competitive; transferring embeddings learned from perturbation data can matter.
- [Wenkel et al., TxPert, *Nature Biotechnology* (2026)](https://www.nature.com/articles/s41587-026-03113-4) — multiple biological graphs and held-out cell line evaluation; its benchmark family/measurement exposure is not a competition permission statement.
- Scout A [July 2026 decomposition preprint](https://www.biorxiv.org/content/10.64898/2026.07.24.740459v1.full) and source audit — preprint source link was inaccessible to the synthesis browser at this review; source-derived study claims here are attributed to Scout A, not independently reverified full text.
- [Official challenge rules](https://virtualcellchallenge.org/rules) and previously supplied September 16 text — consult organizer for disputed experimental response-memory use.

**Next interaction:** complete C01A/C04; run one GPT-DATA-PRIORITY pass using actual control QC + C04 data registry; if no public response data are ready, finish baseline entry and mark scientific experiments BLOCKED. Keep Scout A/B separate in `docs/research` and supply both to Gate 01 adjudicator unchanged.
