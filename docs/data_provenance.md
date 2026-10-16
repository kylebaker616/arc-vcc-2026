# Data provenance

C00 registered no datasets. C01 hashed and inspected the official validation controls that were already on disk. C01A wrote assay summaries from those same files: per-context depth quantiles, zero fractions, detected-gene counts, the official gene order, and `ntc_id` aggregates. The summaries are `reports/assay/controls_summary.json`, `reports/assay/controls_summary.csv`, and `reports/steps/C01A.json`. They contain no per-cell counts. The package does not download data and does not copy challenge matrices into Git.

Those controls stay in the directory named by `VCC_DATA_ROOT`. Reports store `${VCC_DATA_ROOT}/...` aliases. Source code does not embed a home-directory path. Final D/E/F controls, when they exist, use `VCC_DATA_ROOT_FINAL` and were not requested. The package refuses a final-control download before 2026-10-22.

`data/manifests/validation.json` is the hash provenance record. `data/cache/validation_control_stats.json` stores quantiles and hashes only. Missing genes in later training tables are masked. They are not filled with a measured zero.

| dataset_id | source | version_or_date | sha256 | license | modality | role | fold_ids | status |
|---|---|---|---|---|---|---|---|---|
| vcc2026-val-controls | official bundle listed by `vcc datasets list` as `controls` | panel `vcc2026-val-1`, partition `val`, file dates 2026-08-19 | per-file hashes in `data/manifests/validation.json` | organizer challenge distribution | CRISPRi NTC controls | validation controls; not training labels | none | inspected in backed mode; matrices outside Git |
| replogle2022-k562-essential-raw-bulk | Figshare+ DOI 10.25452/figshare.plus.20029387 | file `K562_essential_raw_bulk_01.h5ad`, 79,766,954 bytes | sha256 `80de95e54fcbca0e0537d569b43ec92fde6bd0482801505504baebe3118dcadf`; md5 matches Figshare `8321d5d3ffc99db2a5c71edca4189735` | CC BY 4.0 | CRISPRi, 10x Chromium Perturb-seq, day 6, not Flex | response supervision | `dev_whole_context` train; family targets also sit in `dev_never_trained_target` | downloaded |
| replogle2022-k562-gwps-raw-bulk | same Figshare article, file id 35774443 | file `K562_gwps_raw_bulk_01.h5ad`, 374,587,922 bytes | sha256 `7cec96b3b76169abbf6b6ab9d10bf00d71d942d89e63292351f745e130b154db`; md5 matches Figshare computed and supplied `4570b53c9d62ff6df281e622f0350060` | CC BY 4.0 | CRISPRi, 10x Chromium Perturb-seq, day 8, not Flex | optional donor for the registered C04B retrieval comparison; not written into the C04 essential tables | not in the frozen C04 folds | downloaded |
| replogle2022-rpe1-essential-raw-bulk | same Figshare article | file `rpe1_raw_bulk_01.h5ad`, 95,350,546 bytes | sha256 `603c655f1cfa41d649baf3ae63fca224cc11f297e40d4ed59d390b1e8d2e2db2`; md5 matches Figshare `74765fa87635467a869ea972356ae0e7` | CC BY 4.0 | CRISPRi, 10x Chromium Perturb-seq, not Flex | response supervision | same training folds as K562 | downloaded |
| jiang2024-parse-crispri | Zenodo DOI 10.5281/zenodo.14518762 | `DE_results_all_pathway.zip`, 324,112,587 bytes | sha256 of the zip is in `reports/dataset_manifest.json`; md5 matches Zenodo `f077cba680a1affc599f5153d99b0e45` | CC BY 4.0 | CRISPRi, Parse Evercode, cytokine stimulated, not Flex | context transfer | `jiang_a549` is the development holdout; BXPC3, HAP1, HT29, and MCF7 are sealed; K562 is excluded as not independent | downloaded |
| arc2025-h1-training | Arc public GCS object named in the v0.2.0 benchmark manifest | 15,482,497,461 bytes | sha256 `a09977104fefb622368ca74b50c9d3c1e891733e6c83db07acfca49b0219c02b` | public challenge object; not relicensed by the third-party zip | 10x Flex CRISPRi | Flex calibration / secondary labels only if a later step uses it as an unseen context | none in C04 | not downloaded; above the 10 GB confirmation line |
| forrestsheldon/vcc2026-h1-benchmark | GitHub release v0.2.0 | zip 27,511,358 bytes | sha256 in `reports/h1_benchmark_inventory.json` | MIT code; derived reference not relicensed | third-party development benchmark | not a training source | none | zip inventoried; reference rows were not copied into a training table |
| nadig2024-hepg2-jurkat | GEO GSE264667 | FTP index lists about 5.2G and 8.7G | not hashed locally | license not stated on the FTP listing | CRISPRi | candidate response labels | none | not downloaded |
| hgnc-complete-set | https://www.genenames.org/download/statistics-and-files/ | local file under `data/raw/` | not a response matrix | HGNC public-use policy | gene groups | family block for `METTL16`, `TFB1M`, `TFB2M` | `dev_never_trained_target` | downloaded |

## Rules for the next rows

- Record the source URL or DOI, the retrieval date, and the file hash before a training run can name the dataset.
- Record the permitted use in `docs/license_ledger.md` before the dataset id appears in a `TrainingArtifactManifest`.
- Perturbation modality stays explicit. CRISPRi and CRISPRko responses are not merged by default.
- `input_data_origin` on contracts is a dataset identifier such as `public-crispri-replogle`. It is not a filesystem path.
- Inference manifests may name official control features, licensed target features, frozen weights, and the phase manifest. They may not name experimental perturbation-response files.
- A sealed holdout, once declared, is not inspected for error detail during development. C00 does not create that holdout.

## C06 control use

C06 first re-hashed `gene_names.csv` and `pert_counts.csv` while `manifest.json` and the three context H5AD files were absent. Those matrices were not downloaded and no substitute composition was built. After they were restored in `${VCC_DATA_ROOT}`, C06 hashed all six files again. Each matches the C01 SHA-256 below. The three matrices were read in backed mode and CSR chunks: 18,400 by 18,533 integer-valued NTC cells, official gene order, 46 guides. The frozen C05 checkpoint was read and not rewritten. Sealed Jiang response files were byte-hashed only. The generated file is `predictions/c06/validation_model.h5ad` (17,465,783,253 bytes, SHA-256 `91ec101f8b2109a1063ccafbe7a357128da6e2a1c714466539c2c20de373fafd`) and the packaged file is `predictions/c06/validation_model.vcc` (3,855,226,880 bytes, SHA-256 `84d22f3723c485e12560129ba5c03f03e4ef3b4701b113179cf40d5310c5d9fc`). Both stay outside Git.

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
