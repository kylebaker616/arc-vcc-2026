#!/usr/bin/env python3
"""Audit K562 genome-wide pseudobulk target coverage against VCC targets.

Usage (inside RunPod project after download):
    uv run python scripts/c04b_gwps_audit.py \
       --h5ad data/raw/replogle/K562_gwps_raw_bulk_01.h5ad \
       --panel /workspace/vcc-data/pert_counts.csv \
       --gene-axis /workspace/vcc-data/gene_names.csv \
       --output reports/c04b_gwps_coverage.json

Does not touch model weights/folds, inspect sealed Jiang, or load the expression matrix.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(16 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def read_panel(path: Path, explicit_column: str | None):
    import pandas as pd
    df = pd.read_csv(path)
    default = ['target_gene', 'perturbation', 'pert', 'gene', 'target']
    choices = [explicit_column] if explicit_column else [x for x in default if x in df.columns]
    if len(choices) == 1 and choices[0] in df.columns:
        vals = df[choices[0]]
    elif not explicit_column and df.shape[1] == 1:
        vals = df.iloc[:, 0]
    else:
        raise ValueError(f'Cannot unambiguously identify panel target column in {list(df.columns)}; pass --panel-col')
    return sorted({str(x).strip() for x in vals.dropna() if str(x).strip()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--h5ad', required=True, type=Path)
    parser.add_argument('--panel', required=True, type=Path)
    parser.add_argument('--gene-axis', type=Path)
    parser.add_argument('--panel-col')
    parser.add_argument('--obs-target-col', help='Explicit target column. If absent, script stops when ambiguous.')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()

    import anndata as ad
    import pandas as pd
    panel = read_panel(args.panel, args.panel_col)
    adata = ad.read_h5ad(args.h5ad, backed='r')
    try:
        col_candidates = ['target_gene', 'gene', 'perturbation', 'target', 'gene_transcript']
        cols = list(adata.obs.columns)
        if args.obs_target_col:
            if args.obs_target_col not in cols:
                raise ValueError(f'--obs-target-col not present: {args.obs_target_col}. Available: {cols}')
            col = args.obs_target_col
        else:
            options = [x for x in col_candidates if x in cols]
            if len(options) != 1:
                raise ValueError(f'Cannot unambiguously select perturbation label column among {cols}: {options}; pass --obs-target-col')
            col = options[0]
        values = adata.obs[col].dropna().astype(str).str.strip()
        # Never treat measured-gene expression or presence in var as evidence of perturbation.
        non_target = {'non-targeting', 'non targeting', 'nontargeting', 'ntc', 'control', 'none', 'nan', 'non-targeting guide', 'non-targeting control'}
        values = values[~values.str.lower().isin(non_target)]
        counts = values.value_counts()
        targeted = set(counts.index)
        overlap = sorted(targeted.intersection(panel))
        measured_axes = set(map(str, adata.var_names))
        expr_intersection = sorted(set(panel).intersection(measured_axes))
        result = {
            'source_file': str(args.h5ad), 'sha256': sha256_file(args.h5ad),
            'source_pseudobulk_shape': list(adata.shape), 'target_label_column': col,
            'obs_columns': cols, 'var_columns': list(adata.var.columns),
            'panel_count': len(panel), 'targeted_distinct_raw': len(targeted),
            'panel_targeted_overlap_count': len(overlap),
            'panel_targeted_overlap_pct': round(100*len(overlap)/max(1,len(panel)),2),
            'panel_targeted_overlap_symbols': overlap,
            'panel_not_targeted_symbols': sorted(set(panel)-targeted),
            'panel_measured_expression_axis_count': len(expr_intersection),
            'panel_measured_expression_axis_symbols': expr_intersection,
            'targeted_conditions_per_panel_symbol': {x: int(counts[x]) for x in overlap},
            'qc_status': 'NOT_ASSESSED',
            'warning': 'Target label presence does not establish effective knockdown, significant biological response, or independent context generalization. Apply source-specific QC, confirm controls, and recompute usable coverage before training.'
        }
        if args.gene_axis:
            expected = pd.read_csv(args.gene_axis, header=None).iloc[:,0].astype(str)
            result['official_gene_axis_count'] = len(expected)
            result['source_expression_axis_in_official_count'] = len(measured_axes.intersection(expected))
            result['official_gene_axis_absent_in_source_count'] = len(set(expected)-measured_axes)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n', encoding='utf-8')
        print(f'GWPS observed target overlap: {len(overlap)}/{len(panel)} ({result["panel_targeted_overlap_pct"]}%)')
        print(f'Measured expression-axis panel overlap: {len(expr_intersection)}/{len(panel)}')
        print(f'QC still required. Wrote {args.output}')
    finally:
        adata.file.close()


if __name__ == '__main__':
    main()
