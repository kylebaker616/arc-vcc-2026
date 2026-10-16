# License ledger

Personal competition entry. No dependency below is a grant to use the PIE checkpoint, employer machines, or unpublished data.

| component | version | license | use in this project |
|---|---|---|---|
| vcc26 source | 0.1.0 | unpublished personal project | competition pipeline |
| Python | 3.12.13 (`.python-version` pins 3.12) | PSF | local runtime via `uv` |
| numpy | 2.5.4 | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0 | arrays |
| scipy | 1.18.1 | BSD (OSI classifier on the installed distribution) | sparse counts |
| pandas | 3.0.6 | BSD-3-Clause | tables |
| anndata | 0.13.4 | BSD-3-Clause | backed H5AD reads of official controls in C01 |
| h5py | 3.16.0 | BSD-3-Clause | HDF5 access |
| scikit-learn | 1.9.1 | BSD-3-Clause | later classical models; not fit in C00 |
| PyYAML | 6.0.3 | MIT | configs |
| pyarrow | 26.0.0 | Apache-2.0 | compact observation tables in C04 |
| pytest | 9.1.1 | MIT | tests |
| ruff | 0.17.0 | MIT | lint |
| PyTorch / CUDA | not installed | — | excluded from the default environment |
| PIE checkpoint `arcinstitute/PIE_replogle_xdataset` | weights not downloaded (966,412,013 bytes) | Arc PIE Model Non-Commercial License, updated 2026-10-02; code is CC BY-NC-SA 4.0 | `pie_enabled` stays false; entrant category is unverified, so C04 marks PIE `DEFER` |
| Official VCC controls and CLI | organizer distribution, `vcc` 0.2.2 | challenge use; files stay outside Git | hashed and inspected in C01; not vendored |
| Replogle 2022 essential raw pseudobulk | Figshare+ 10.25452/figshare.plus.20029387, files `K562_essential_raw_bulk_01.h5ad` and `rpe1_raw_bulk_01.h5ad` | CC BY 4.0 | training response labels; matrices stay outside Git |
| Replogle 2022 K562 genome-wide raw pseudobulk | same article, file `K562_gwps_raw_bulk_01.h5ad` (id 35774443), day 8 | CC BY 4.0 | C04B donor audit and optional retrieval; not merged into the frozen essential tables |
| Jiang 2024 Mixscale DE | Zenodo 10.5281/zenodo.14518762, `DE_results_all_pathway.zip` | CC BY 4.0 | development and sealed context-transfer labels; not pooled with Replogle |
| Nadig 2024 HepG2/Jurkat raw single-cell | GEO GSE264667 | copyright license not stated on the FTP listing | not downloaded |
| HGNC complete set | genenames.org public download | HGNC states no restrictions on access or use | gene-family block only |
| DepMap CRISPR gene effect | portal download | CC BY 4.0 upstream | not downloaded |
| `xinyizhanglab/perturbation-decomposition` @ `a152147` | README says MIT; GitHub license API is null and the tree has no LICENSE file | code license unverified; processed data absent | C04 status `BLOCKED`; C04R not run |
| Third-party H1 benchmark v0.2.0 | `forrestsheldon/vcc2026-h1-benchmark` | code MIT; the derived reference does not relicense Arc H1 | inventoried only; not a training table and not the primary holdout |

`log_artifact_licenses: true`. A training manifest cannot turn PIE or inference-time response memory on by omitting the ledger.

Employer resources stay unused while `resource_mode` is `personal`. Clearing that separation is an authorization artifact, not an assumption.

Versions above are the distributions installed by `uv sync` and pinned in `uv.lock`. Transitive packages from anndata (including pydantic and zarr) are in the lockfile and are not competition models. PyTorch is absent from `uv.lock`.
