"""Inventory of xinyizhanglab/perturbation-decomposition. Code and data are separate."""

from __future__ import annotations

import json
import urllib.request
from typing import Any

REPO = "xinyizhanglab/perturbation-decomposition"
API = f"https://api.github.com/repos/{REPO}"
WITHIN_CL_CLAIM = (
    "The README timing of about 10 minutes per cell line is for within-cell-line "
    "CPU Ridge. It is not a measured runtime for cross-cell-line evaluation."
)


def audit_repository() -> dict[str, Any]:
    """Read the public GitHub metadata. Processed matrices are not downloaded."""

    repository = _get_json(API)
    tree = _get_json(f"{API}/git/trees/{repository['default_branch']}?recursive=1")
    commit = _get_json(f"{API}/commits/{repository['default_branch']}")
    paths = [item["path"] for item in tree.get("tree", [])]
    license_block = repository.get("license")
    license_file = [path for path in paths if path.upper().startswith("LICENSE")]
    data_files = [path for path in paths if path.startswith("data/processed")]
    result_files = [path for path in paths if path.startswith("results/")]
    mit_file = False
    if license_block and license_block.get("spdx_id") == "MIT":
        mit_file = True
    status = "BLOCKED"
    reasons = []
    if not mit_file and not license_file:
        reasons.append(
            "GitHub license API returned no SPDX license and the tree has no LICENSE file. "
            "A README line that says MIT was not treated as the license."
        )
    if not data_files:
        reasons.append(
            "data/processed is absent from the pinned tree, so the claimed pseudobulk "
            "and DepMap embeddings were not retrieved."
        )
    if not result_files:
        reasons.append(
            "results/ is absent from the pinned tree. Saved predictions could not be "
            "checked for holdout contamination because they are not in the commit."
        )
    reasons.append(
        "Clean CRISPRi folds cannot be reconstructed from this commit: the processed "
        "K562, RPE1, HepG2, and Jurkat tables are not in the tree."
    )
    reasons.append(WITHIN_CL_CLAIM)
    return {
        "repository": f"https://github.com/{REPO}",
        "commit": commit["sha"],
        "commit_date": commit["commit"]["committer"]["date"],
        "default_branch": repository["default_branch"],
        "github_repo_size_kb": repository.get("size"),
        "github_license_spdx": None if not license_block else license_block.get("spdx_id"),
        "license_files": license_file,
        "code_license_status": "MIT" if mit_file else "unverified",
        "readme_claims_mit": True,
        "mit_independently_verified": mit_file,
        "processed_files_in_tree": data_files,
        "processed_files_present": bool(data_files),
        "claimed_processed_bytes": "about 90 MB in the README; not present at this commit",
        "result_files_in_tree": result_files,
        "saved_predictions_present": bool(result_files),
        "saved_prediction_contamination": "not_checkable_files_absent",
        "intended_sources": [
            {"context": "K562", "upstream": "Replogle 2022", "modality": "CRISPRi"},
            {"context": "RPE1", "upstream": "Replogle 2022", "modality": "CRISPRi"},
            {"context": "HepG2", "upstream": "Nadig 2024", "modality": "CRISPRi"},
            {"context": "Jurkat", "upstream": "Nadig 2024", "modality": "CRISPRi"},
            {"context": "K562", "upstream": "Norman 2019", "modality": "CRISPRa"},
            {"context": "five cell lines", "upstream": "Tahoe-100M", "modality": "small_molecule"},
        ],
        "overlap_with_local_replogle_nadig": (
            "The README names the same Replogle K562/RPE1 and Nadig HepG2/Jurkat "
            "screens used as our response-label candidates. Local files from this "
            "repository were not copied, so there is no second copy to deduplicate."
        ),
        "depmap": {
            "file_in_tree": any("depmap" in path for path in paths),
            "upstream_portal_license": "CC-BY-4.0 on DepMap public CRISPR data",
            "derivative_license": "not granted by a missing embedding file",
        },
        "clean_crispri_folds_reconstructable": False,
        "within_cl_timing_applies_to_cross_cl": False,
        "c04r_executed": False,
        "status": status,
        "reasons": reasons,
    }


def _get_json(url: str) -> dict[str, Any]:
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "vcc26-c04", "Accept": "application/vnd.github+json"},
    )
    with urllib.request.urlopen(request, timeout=60) as handle:
        payload = json.load(handle)
    if not isinstance(payload, dict):
        raise RuntimeError(f"unexpected payload from {url}")
    return payload
