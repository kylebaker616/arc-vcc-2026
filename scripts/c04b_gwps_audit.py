#!/usr/bin/env python3
"""Audit K562 genome-wide pseudobulk target coverage against VCC targets.

Usage (inside the project after download):
    uv run python scripts/c04b_gwps_audit.py \
       --h5ad data/raw/replogle/K562_gwps_raw_bulk_01.h5ad \
       --panel /workspace/vcc-data/pert_counts.csv \
       --gene-axis /workspace/vcc-data/gene_names.csv \
       --obs-target-col gene_transcript \
       --output reports/c04b_gwps_coverage.json

Does not touch model weights/folds, inspect sealed Jiang, or load the expression matrix.
Target labels come from the obs index, not from expression ``var_names``.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from vcc26.data.gwps import expression_symbols, read_official_symbols, symbol_from_label

_PANEL_COLUMNS = ("target_gene", "perturbation", "pert", "gene", "target")
_OBS_COLUMNS = ("target_gene", "gene", "perturbation", "target", "gene_transcript")
_NON_TARGETS = frozenset(
    {
        "non-targeting",
        "non targeting",
        "nontargeting",
        "ntc",
        "control",
        "none",
        "nan",
        "non-targeting guide",
        "non-targeting control",
    }
)
_COVERAGE_WARNING = (
    "Target label presence does not establish effective knockdown, significant "
    "biological response, or independent context generalization. Apply "
    "source-specific QC, confirm controls, and recompute usable coverage "
    "before training."
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(16 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_panel(path: Path, explicit_column: str | None) -> list[str]:
    import pandas as pd

    frame = pd.read_csv(path)
    if explicit_column:
        choices = [explicit_column]
    else:
        choices = [name for name in _PANEL_COLUMNS if name in frame.columns]
    if len(choices) == 1 and choices[0] in frame.columns:
        values = frame[choices[0]]
    elif not explicit_column and frame.shape[1] == 1:
        values = frame.iloc[:, 0]
    else:
        columns = list(frame.columns)
        raise ValueError(
            "Cannot unambiguously identify panel target column in "
            f"{columns}; pass --panel-col"
        )
    return sorted({str(item).strip() for item in values.dropna() if str(item).strip()})


def _label_series(adata, explicit: str | None):
    columns = list(adata.obs.columns)
    index_name = None if adata.obs.index.name is None else str(adata.obs.index.name)
    if explicit:
        if explicit in columns:
            return explicit, adata.obs[explicit].astype(str)
        if explicit == index_name:
            return explicit, adata.obs.index.to_series().astype(str)
        raise ValueError(
            f"--obs-target-col not present: {explicit}. "
            f"Available columns: {columns}; index name: {index_name}"
        )
    options = [name for name in _OBS_COLUMNS if name in columns]
    if index_name in _OBS_COLUMNS and index_name not in options:
        options.append(index_name)
    if len(options) != 1:
        raise ValueError(
            "Cannot unambiguously select perturbation label column among "
            f"{columns} (index name {index_name}): {options}; pass --obs-target-col"
        )
    chosen = options[0]
    if chosen in columns:
        return chosen, adata.obs[chosen].astype(str)
    return chosen, adata.obs.index.to_series().astype(str)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", required=True, type=Path)
    parser.add_argument("--panel", required=True, type=Path)
    parser.add_argument("--gene-axis", type=Path)
    parser.add_argument("--panel-col")
    parser.add_argument(
        "--obs-target-col",
        help="Explicit target column or obs index name. If absent, script stops when ambiguous.",
    )
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    import anndata as ad

    panel = read_panel(args.panel, args.panel_col)
    adata = ad.read_h5ad(args.h5ad, backed="r")
    try:
        columns = list(adata.obs.columns)
        column, raw_series = _label_series(adata, args.obs_target_col)
        raw_values = raw_series.dropna().astype(str).str.strip()
        parsed = raw_values.map(symbol_from_label)
        unparsed_overlap = sorted(set(raw_values).intersection(panel))
        values = parsed[~parsed.str.lower().isin(_NON_TARGETS)]
        counts = values.value_counts()
        targeted = set(counts.index)
        overlap = sorted(targeted.intersection(panel))
        measured_symbols = set(expression_symbols(adata.var))
        var_names = {str(name) for name in adata.var_names}
        expressed = sorted(set(panel).intersection(measured_symbols))
        panel_count = len(panel)
        overlap_count = len(overlap)
        result = {
            "source_file": str(args.h5ad),
            "sha256": sha256_file(args.h5ad),
            "source_pseudobulk_shape": list(adata.shape),
            "target_label_column": column,
            "target_labels_parsed_from_constructs": True,
            "obs_columns": columns,
            "obs_index_name": None if adata.obs.index.name is None else str(adata.obs.index.name),
            "var_columns": list(adata.var.columns),
            "expression_axis_field": (
                "var.gene_name" if "gene_name" in adata.var.columns else "var_names"
            ),
            "panel_count": panel_count,
            "targeted_distinct_raw": len(targeted),
            "panel_unparsed_index_overlap_count": len(unparsed_overlap),
            "panel_targeted_overlap_count": overlap_count,
            "panel_targeted_overlap_pct": round(
                100 * overlap_count / max(1, panel_count),
                2,
            ),
            "panel_targeted_overlap_symbols": overlap,
            "panel_not_targeted_symbols": sorted(set(panel) - targeted),
            "panel_measured_expression_axis_count": len(expressed),
            "panel_measured_expression_axis_symbols": expressed,
            "panel_var_names_overlap_count": len(set(panel).intersection(var_names)),
            "targeted_conditions_per_panel_symbol": {
                symbol: int(counts[symbol]) for symbol in overlap
            },
            "qc_status": "NOT_ASSESSED",
            "warning": _COVERAGE_WARNING,
        }
        if args.gene_axis:
            expected_genes = set(read_official_symbols(args.gene_axis))
            result["official_gene_axis_count"] = len(expected_genes)
            result["source_expression_axis_in_official_count"] = len(
                measured_symbols.intersection(expected_genes)
            )
            result["official_gene_axis_absent_in_source_count"] = len(
                expected_genes - measured_symbols
            )
        args.output.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
        args.output.write_text(payload, encoding="utf-8")
        percent = result["panel_targeted_overlap_pct"]
        print(f"GWPS observed target overlap: {overlap_count}/{panel_count} ({percent}%)")
        print(f"Measured expression-axis panel overlap: {len(expressed)}/{panel_count}")
        print(f"QC still required. Wrote {args.output}")
    finally:
        adata.file.close()


if __name__ == "__main__":
    main()
