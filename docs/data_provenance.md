# Data provenance

C00 registered no datasets. C01 hashed and inspected the official validation controls that were already on disk. C01A wrote assay summaries from those same files: per-context depth quantiles, zero fractions, detected-gene counts, the official gene order, and `ntc_id` aggregates. The summaries are `reports/assay/controls_summary.json`, `reports/assay/controls_summary.csv`, and `reports/steps/C01A.json`. They contain no per-cell counts. The package does not download data and does not copy challenge matrices into Git.

Those controls stay in the directory named by `VCC_DATA_ROOT`. Reports store `${VCC_DATA_ROOT}/...` aliases. Source code does not embed a home-directory path. Final D/E/F controls, when they exist, use `VCC_DATA_ROOT_FINAL` and were not requested. The package refuses a final-control download before 2026-10-22.

`data/manifests/validation.json` is the hash provenance record. `data/cache/validation_control_stats.json` stores quantiles and hashes only. Missing genes in later training tables are masked. They are not filled with a measured zero.

| dataset_id | source | version_or_date | sha256 | license | modality | role | fold_ids | status |
|---|---|---|---|---|---|---|---|---|
| vcc2026-val-controls | official bundle listed by `vcc datasets list` as `controls` | panel `vcc2026-val-1`, partition `val`, file dates 2026-08-19 | per-file hashes in `data/manifests/validation.json` | organizer challenge distribution | CRISPRi NTC controls | validation controls; not training labels | none | inspected in backed mode; matrices outside Git |

## Rules for the next rows

- Record the source URL or DOI, the retrieval date, and the file hash before a training run can name the dataset.
- Record the permitted use in `docs/license_ledger.md` before the dataset id appears in a `TrainingArtifactManifest`.
- Perturbation modality stays explicit. CRISPRi and CRISPRko responses are not merged by default.
- `input_data_origin` on contracts is a dataset identifier such as `public-crispri-replogle`. It is not a filesystem path.
- Inference manifests may name official control features, licensed target features, frozen weights, and the phase manifest. They may not name experimental perturbation-response files.
- A sealed holdout, once declared, is not inspected for error detail during development. C00 does not create that holdout.

## Outside this repository

These files were already on disk beside the repo during C00. C01 hashed them again and read each H5AD in AnnData backed mode plus CSR chunks. They are not Git objects, not package data, and not training labels. Ground-truth perturbation responses were not in the bundle and were not loaded.

| file | bytes | sha256 |
|---|---:|---|
| manifest.json | 715 | `2c2b5d425df817ca35e9edf08282d12494ce42913ba824375bf0f98a1cc676f5` |
| gene_names.csv | 119,295 | `25bfa66715e186bebabce7ac788bbcea47e2bf59ca70be1f8f3a06f2f0e47201` |
| pert_counts.csv | 1,906 | `f57edd7b912ebd718efc7ee9d0f334772513e7cc418d133ce525470e373b3276` |
| context_A.h5ad | 224,973,316 | `f22e71968487d3da9402769dcd0c73a47851fad4cd7dd25510283c923031fe3e` |
| context_B.h5ad | 210,966,111 | `41557555b3febf6db19fd930b4dd7db88941840077bf985d14dfff959c782380` |
| context_C.h5ad | 226,056,691 | `e090e7c7cfdd0006f689214ba38ba0cd2669578e89c9bc325b65f0bd940c02e0` |
| vcc_2026_controls.zip | 662,118,680 | `329a22bc29cac4f43ad0b846b9bb1a383f7a945c83a8cb0450c465f6dc5cc4b5` |
