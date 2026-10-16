#!/usr/bin/env python3
"""Coverage QC, A549 reassignment, and the optional GWPS retrieval comparison.

The audit script remains the label-overlap entry point. This command calls it,
then applies QC strata and a train-only retrieval comparison. It does not open
sealed Jiang contexts or rewrite C04 tables.
"""

from __future__ import annotations

import os
from pathlib import Path

from vcc26.io.step_c04b import run_c04b


def main() -> None:
    repo = Path(__file__).resolve().parents[1]
    data_root = Path(os.environ.get("VCC_DATA_ROOT", "/workspace/vcc-data"))
    document = run_c04b(
        repo=repo,
        h5ad=repo / "data/raw/replogle/K562_gwps_raw_bulk_01.h5ad",
        panel_path=data_root / "pert_counts.csv",
        gene_axis_path=data_root / "gene_names.csv",
        processed_dir=repo / "data/processed/c04",
        assay_summary=repo / "reports/assay/controls_summary.json",
        audit_output=repo / "reports/c04b_gwps_coverage.json",
        qc_output=repo / "reports/c04b_gwps_qc.json",
        pairs_output=repo / "reports/experiments/c04b_retrieval_pairs.csv",
        step_output=repo / "reports/steps/C04B.json",
    )
    seen = document["development_reassignment"]
    print(
        f"C04B {document['decision']}: GWPS panel targets "
        f"{document['qc']['gwps_raw_targeted_panel']}/300; "
        f"A549 seen {seen['original_seen']} on essential screens, "
        f"{seen['augmented_seen']} after GWPS"
    )
    print(document["reason"])


if __name__ == "__main__":
    main()
