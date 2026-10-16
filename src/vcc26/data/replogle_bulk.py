"""Official Replogle essential-screen pseudobulk on the CPM scale.

The Figshare matrices are already population means, not single cells. Guide
efficiency is copied from the published on-target ``pct_expr`` column when that
column exists. It is not estimated for any other context.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from vcc26.data.anndata_adapter import read_expression
from vcc26.data.tables import ResponseTable
from vcc26.data.transforms import log2_fc, row_cpm
from vcc26.errors import DataError

CONTROL_SYMBOL = "non-targeting"
CONTROL_METHOD = "mean_cpm_of_core_control_non_targeting_pseudobulk_rows"


def parse_construct(obs_name: str) -> str:
    parts = obs_name.split("_")
    if CONTROL_SYMBOL in parts:
        return CONTROL_SYMBOL
    if len(parts) >= 4 and parts[-1].startswith("ENSG"):
        return "_".join(parts[1:-2])
    if len(parts) >= 2:
        return parts[1]
    raise DataError(f"cannot parse a target symbol from {obs_name}")


def load_replogle_bulk(
    path: Path,
    *,
    dataset_id: str,
    context_id: str,
    cell_line: str,
) -> ResponseTable:
    counts, frame = read_expression(path)
    obs = frame.obs
    required = {"core_control", "num_cells_filtered", "UMI_count_unfiltered"}
    missing = required - set(obs.columns)
    if missing:
        raise DataError(f"{path.name} is missing observation columns {sorted(missing)}")
    if "gene_name" not in frame.var.columns:
        raise DataError(f"{path.name} has no gene_name column")
    genes = _gene_axis(frame.var)
    symbols = [parse_construct(str(name)) for name in obs.index]
    core = obs["core_control"].astype(bool).to_numpy()
    is_control = np.array([symbol == CONTROL_SYMBOL for symbol in symbols], dtype=bool)
    if int(core.sum()) < 1:
        raise DataError(f"{context_id} has no core-control rows")
    if np.any(core & ~is_control):
        raise DataError(f"{context_id} marks a targeting row as core control")
    control_cpm = row_cpm(counts[core]).mean(axis=0)
    pert = ~is_control
    if int(pert.sum()) < 1:
        raise DataError(f"{context_id} has no perturbation rows")
    pert_index = np.flatnonzero(pert)
    pert_counts = counts[pert]
    pert_cpm = row_cpm(pert_counts)
    logfc = np.vstack([log2_fc(row, control_cpm) for row in pert_cpm]).astype(np.float32)
    detection = (pert_counts > 0).mean(axis=1).astype(np.float64)
    obs_pert = obs.iloc[pert_index]
    knockdown = _knockdown(obs_pert)
    cell_count = obs_pert["num_cells_filtered"].to_numpy(dtype=np.float64)
    # The source column is a population UMI summary, not a measured per-cell median.
    median_umi = np.full(int(pert.sum()), np.nan, dtype=np.float64)
    names = [str(name) for name, keep in zip(obs.index, pert, strict=True) if keep]
    targets = [symbol for symbol, keep in zip(symbols, pert, strict=True) if keep]
    empty = tuple("" for _ in names)
    return ResponseTable(
        dataset_id=dataset_id,
        context_id=context_id,
        cell_line=cell_line,
        source_role="response_supervision",
        license_id="CC-BY-4.0",
        license_status="clear",
        modality="CRISPRi",
        source_assay="10x_chromium_perturb_seq_not_flex",
        flex=False,
        control_method=CONTROL_METHOD,
        response_representation="cpm_log2fc_pseudocount_1",
        de_method=None,
        genes=genes,
        target_gene=tuple(targets),
        guide_id=tuple(names),
        condition_id=empty,
        batch_label=empty,
        knockdown_efficiency_observed_or_null=knockdown,
        median_umi=median_umi,
        cell_count=cell_count,
        detection_rate=detection,
        logfc=logfc,
        modalities_combined=False,
        independent_context=True,
        notes=(
            "Pseudobulk means from the official Figshare raw-bulk file. "
            "median_umi is null because UMI_count_unfiltered is not a median. "
            "Genome-wide DE was not recomputed: the file has no per-gene replicate table. "
            "On-target knockdown is the published fractional reduction, -pct_expr."
        ),
    )


def _gene_axis(var: pd.DataFrame) -> tuple[str, ...]:
    symbols = var["gene_name"].astype(str).tolist()
    ensembl = [str(item) for item in var.index]
    counts: dict[str, int] = {}
    for symbol in symbols:
        counts[symbol] = counts.get(symbol, 0) + 1
    axis = []
    for symbol, gene_id in zip(symbols, ensembl, strict=True):
        if counts[symbol] > 1:
            axis.append(f"{symbol}__{gene_id}")
        else:
            axis.append(symbol)
    if len(set(axis)) != len(axis):
        raise DataError("gene axis still contains duplicate labels")
    return tuple(axis)


def _knockdown(obs_pert: pd.DataFrame) -> np.ndarray:
    out = np.full(len(obs_pert), np.nan, dtype=np.float64)
    if "pct_expr" not in obs_pert.columns:
        return out
    published = obs_pert["pct_expr"].to_numpy(dtype=np.float64)
    # pct_expr is fold_expr - 1 for the on-target gene. Reduction is the negation.
    out[:] = -published
    return out
