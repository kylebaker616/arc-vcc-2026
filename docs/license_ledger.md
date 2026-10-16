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
| pytest | 9.1.1 | MIT | tests |
| ruff | 0.17.0 | MIT | lint |
| PyTorch / CUDA | not installed | — | excluded on the M1 workstation |
| PIE checkpoint `arcinstitute/PIE_replogle_xdataset` | not used | published noncommercial terms; prize use is not cleared here | blocked while `pie_enabled` is false |
| Official VCC controls and CLI | organizer distribution, `vcc` 0.2.2 | challenge use; files stay outside Git | hashed and inspected in C01; not vendored |
| Third-party H1 benchmark | not used | — | development diagnostic only, and only in a later step |

`log_artifact_licenses: true`. A training manifest cannot turn PIE or inference-time response memory on by omitting the ledger.

Employer resources stay unused while `resource_mode` is `personal`. Clearing that separation is an authorization artifact, not an assumption.

Versions above are the distributions installed by `uv sync` and pinned in `uv.lock`. Transitive packages from anndata (including pydantic and zarr) are in the lockfile and are not competition models. PyTorch is absent from `uv.lock`.
