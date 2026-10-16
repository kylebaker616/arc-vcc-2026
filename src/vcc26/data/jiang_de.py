"""Jiang 2024 Mixscale log2 fold changes, one table per cell line.

Values published as NA stay missing. They are not written as zeros. The files
do not contain raw counts, so CPM and guide efficiency are not invented.
"""

from __future__ import annotations

import csv
import io
import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np

from vcc26.data.tables import ResponseTable
from vcc26.errors import DataError

LICENSE_ID = "CC-BY-4.0"
DE_METHOD = "mixscale_weighted_de_author_log2fc"


def load_jiang_contexts(path: Path) -> list[ResponseTable]:
    if not zipfile.is_zipfile(path):
        raise DataError(f"{path.name} is not the Jiang DE zip")
    buckets: dict[str, list[dict[str, object]]] = defaultdict(list)
    with zipfile.ZipFile(path) as archive:
        members = [
            name
            for name in archive.namelist()
            if name.endswith("_pathway_DE_results.txt") and not name.startswith("__MACOSX")
        ]
        if not members:
            raise DataError("Jiang zip contains no pathway DE tables")
        raw_rows: list[tuple[str, str, str, tuple[str, ...], dict[str, np.ndarray]]] = []
        gene_ids: set[str] = set()
        for name in members:
            target, condition, file_genes, columns = _read_member(archive, name)
            if len(file_genes) != len(set(file_genes)):
                raise DataError(f"{name} repeats a gene id")
            gene_ids.update(file_genes)
            raw_rows.append((target, condition, name, file_genes, columns))
        genes = tuple(sorted(gene_ids))
        index = {gene: position for position, gene in enumerate(genes)}
        for target, condition, _name, file_genes, columns in raw_rows:
            for line, values in columns.items():
                effect = np.full(len(genes), np.nan, dtype=np.float32)
                for gene, value in zip(file_genes, values, strict=True):
                    if np.isfinite(value):
                        effect[index[gene]] = value
                if int(np.isfinite(effect).sum()) == 0:
                    continue
                buckets[line].append(
                    {"target": target, "condition": condition, "logfc": effect}
                )
    if not buckets:
        raise DataError("Jiang zip produced no finite log2 fold changes")
    tables = []
    for line in sorted(buckets):
        rows = buckets[line]
        logfc = np.vstack([row["logfc"] for row in rows])
        targets = tuple(str(row["target"]) for row in rows)
        conditions = tuple(str(row["condition"]) for row in rows)
        n_obs = len(rows)
        cell_line_key = line.lower()
        independent = cell_line_key != "k562"
        tables.append(
            ResponseTable(
                dataset_id="jiang2024-parse-crispri",
                context_id=f"jiang_{cell_line_key}",
                cell_line=line,
                source_role="context_transfer" if independent else "same_cell_line_not_independent",
                license_id=LICENSE_ID,
                license_status="clear",
                modality="CRISPRi",
                source_assay="parse_evercode_perturb_seq_cytokine_stimulated_not_flex",
                flex=False,
                control_method=DE_METHOD,
                response_representation="mixscale_log2fc",
                de_method=DE_METHOD,
                genes=genes,
                target_gene=targets,
                guide_id=tuple(
                    f"{target}|{condition}|guide_unrecorded"
                    for target, condition in zip(targets, conditions, strict=True)
                ),
                condition_id=conditions,
                batch_label=conditions,
                knockdown_efficiency_observed_or_null=np.full(n_obs, np.nan),
                median_umi=np.full(n_obs, np.nan),
                cell_count=np.full(n_obs, np.nan),
                detection_rate=np.full(n_obs, np.nan),
                logfc=logfc,
                modalities_combined=False,
                independent_context=independent,
                notes=(
                    "Author Mixscale log2FC. NA entries remain NaN. "
                    "Single-cell detection rate, guide efficiency, median UMI, "
                    "and cell counts are absent from this processed table. "
                    + (
                        "K562 matches a Replogle training cell line and is not an "
                        "independent holdout."
                        if not independent
                        else "Cell line is distinct from the Replogle training lines."
                    )
                ),
            )
        )
    return tables


def _read_member(
    archive: zipfile.ZipFile,
    name: str,
) -> tuple[str, str, tuple[str, ...], dict[str, np.ndarray]]:
    target, condition = _labels(name)
    with archive.open(name) as handle:
        text = io.TextIOWrapper(handle, encoding="utf-8", newline="")
        reader = csv.DictReader(text, delimiter=" ")
        if reader.fieldnames is None:
            raise DataError(f"{name} has no header")
        header = list(reader.fieldnames)
        if header[0] != "gene_ID":
            raise DataError(f"{name} does not start with gene_ID")
        lines = _logfc_columns(header)
        file_genes: list[str] = []
        columns = {line: [] for line in lines}
        for row in reader:
            file_genes.append(row["gene_ID"])
            for line in lines:
                columns[line].append(_finite(row.get(f"log2FC_{line}")))
    arrays = {
        line: np.asarray(values, dtype=np.float32) for line, values in columns.items()
    }
    return target, condition, tuple(file_genes), arrays


def _labels(name: str) -> tuple[str, str]:
    parts = name.split("/")
    if len(parts) < 2 or not parts[-2].startswith("Parse_"):
        raise DataError(f"unexpected Jiang path {name}")
    condition = parts[-2].removeprefix("Parse_")
    base = parts[-1]
    suffix = f"_{condition}_pathway_DE_results.txt"
    if not base.endswith(suffix):
        raise DataError(f"unexpected Jiang filename {base}")
    target = base[: -len(suffix)]
    if not target:
        raise DataError(f"empty target in {base}")
    return target, condition


def _logfc_columns(header: list[str]) -> tuple[str, ...]:
    lines = tuple(name.removeprefix("log2FC_") for name in header if name.startswith("log2FC_"))
    if not lines:
        raise DataError("Jiang table has no log2FC columns")
    return lines


def _finite(value: str | None) -> float:
    if value is None:
        return np.nan
    text = value.strip()
    if text == "" or text.upper() == "NA" or text.lower() == "nan":
        return np.nan
    return float(text)
