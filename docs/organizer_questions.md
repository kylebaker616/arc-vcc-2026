# Organizer questions

Roadmap v2.2 states that the email below was sent on October 14, 2026. This repository has no stored reply. Silence is not permission. The conservative flags in `configs/compliance/permissions.yaml` stay in force until a reply is copied here and an authorization artifact names the exact flag to change.

| id | topic | status | repository effect |
|---|---|---|---|
| Q1 | Inference-time measured-response memory | sent; reply not in repo | `retrieval_mode` stays `weights_only` |
| Q2 | Scorer-aware count synthesis | sent; reply not in repo | `decoder_mode` stays `distribution_faithful` |
| Q3 | PIE checkpoint license for a prize entry | sent; reply not in repo | `pie_enabled` stays false |
| Q4 | Literal NTC row reuse | conservative operational choice, not an open blocker | `ntc_mode` stays `fit_and_sample` |
| Q5 | Personal capacity and employer IP | independent of Arc | `resource_mode` stays `personal` |

When a reply arrives, paste the timestamp, the sender, and the verbatim text under the matching question. Record the scope narrowly. Then append `docs/decision_log.md` before any allowlist change.

## Draft that the roadmap records as sent

**To:** help@virtualcellchallenge.org
**Suggested CC for PIE licensing:** legal@arcinstitute.org
**Subject:** VCC 2026 — ML-only rule clarification and PIE checkpoint licensing

Hello Virtual Cell Challenge team,

I'm entering VCC 2026 as an individual and want to ensure my modeling approach complies with the September 16 revision to the Machine Learning Predictions Only rule and with the applicable model licenses. Could you clarify three points?

1. **Inference-time retrieval:** If a trained predictive model uses a frozen database of *public experimental perturbation responses* as a k-nearest-neighbor or attention-based memory at inference time, with learned weighting/transfer rather than simply returning a measured result, is that permitted? Or must the response information be incorporated into trained weights or representations before inference, with no access to measured response vectors during submission generation?

2. **Count generation and calibration:** Is it permissible for an ML model to predict perturbation-response statistics and then use a fixed or publicly trained statistical generator to emit new, non-copied integer single-cell count profiles? Specifically, may shared generator parameters be calibrated against the published scoring rubric on public training/validation data, provided the resulting counts remain biologically coherent and all nonlearned components are disclosed?

3. **PIE license:** Does prize-seeking participation authorize use of the `arcinstitute/PIE_replogle_xdataset` checkpoint (including any applicable fine-tuned or distilled variants), or would this require an express license beyond the published noncommercial PIE model license? If a separate license is necessary, could you direct me to the appropriate process?

I intend to proceed using trained-weight-only transfer, newly generated counts, and no PIE checkpoint unless those uses are clearly permitted. Written clarification would help me avoid a compliant-looking submission that fails finalist validation.

Thank you for organizing the challenge and for your guidance.

Best,
Kyle

**Email provenance:** Drafted October 14, 2026. The roadmap states that this text was sent. A duplicate inquiry needs a specific reason.
