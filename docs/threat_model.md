# Threat model

C00 scope: stop a compliant-looking repository from shipping a rules violation, a secret, or a full-matrix workload. This is an engineering threat model for the pipeline, not a claim about biological risk.

## Assets

- Official control matrices and the phase manifest
- Future public training responses, which may train a model and may not be read at inference
- Frozen weights and the authorization artifacts that would relax a flag
- Submission tokens, `.vcc` files, and the last prize-eligible entry
- The M1 8 GB memory budget

## Boundaries

| boundary | rule | what failure looks like |
|---|---|---|
| Inference inputs | `predict` accepts control features, licensed target features, frozen weights, and the phase manifest | a path or role naming an experimental perturbation response |
| Training inputs | `train` may name response files and, in C00, does not open them | training code imported by the inference module |
| Permissions | disputed flags need an allowlist entry and an authorization artifact | `pie_enabled: true`, `retrieval_mode: trained_memory`, or literal NTC copying with either gate missing |
| Context labels | read `contexts` from the phase manifest in listed order | sorting labels alphabetically and calling the result A/B/C or D/E/F |
| Git | code, configs, tests, and small reports | H5AD, zip archives, checkpoints, `.env`, tokens |
| Compute | local thread caps and no full dense materialization | `.toarray()` / unbacked `read_h5ad()` on a 360,000-cell matrix |
| Spend | RunPod and `vcc submit` require a person | an agent provisioning a pod or submitting a `.vcc` |

## Agents and mistakes

- An editing agent copies a measured response into the inference environment because the file is already on disk.
- A permissions edit treats organizer silence, or `require_written_permission_for_optional: false`, as approval.
- A filename that looks like weights still points at a response table.
- A home-directory path is committed, which ties the repo to one machine and can expose usernames.
- A dense conversion exhausts 8 GB and tempts a partial, corrupted write.

## Controls in this step

- `check_permissions()` raises on disputed flags. The default file matches the conservative map in code.
- `screen_inference_inputs()` rejects forbidden roles and response-like URIs before any reader is called.
- `src/vcc26/pipeline/predict.py` does not import `src/vcc26/pipeline/train.py`.
- `PredictionRequest` has no response-value field. `input_data_origin` rejects filesystem paths.
- `TrainingArtifactManifest` runs the same permission check and screens `inference_inputs`.
- `.gitignore` covers archives, H5AD, virtualenvs, and secret filenames.
- Tests cover flag refusal, manifest order, gene-axis length, seeds, and the leakage boundary.

## Residual risk

C01 checks the real validation manifest, gene alignment, and backed H5AD structure. Unit tests use synthetic fixtures with the same manifest keys, so a later change in the official file is caught by re-running `vcc26 inspect-controls`, not by the fixture tests alone. Authorization artifacts are data, not signatures; a person still has to confirm that a pasted reply matches the issuer. The inference URI screen is a deny-list of name markers, which a renamed file could evade. Later steps should pass structured roles from the manifest rather than rely on filenames alone.
