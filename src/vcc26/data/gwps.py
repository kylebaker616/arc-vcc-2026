"""K562 genome-wide pseudobulk labels, QC strata, and seen/unseen counts.

Expression on a gene axis is not a knockdown. Sealed Jiang contexts are refused.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from vcc26.data.replogle_bulk import parse_construct
from vcc26.errors import DataError

# Local QC rules for this file's published columns. They are not Arc's 80%
# curation threshold and they are not a Molina–Zhang filter.
QC_MIN_FILTERED_CELLS = 50
STRONG_KNOCKDOWN_FRACTION = 0.5
CONFIDENT_ENERGY_P = 0.05

_SEALED_PREFIXES = ("jiang_bxpc3", "jiang_hap1", "jiang_ht29", "jiang_mcf7")
_HEADER_SYMBOLS = frozenset({"gene_name", "target_gene", "perturbation", "gene"})
_NON_TARGETS = frozenset(
    {
        "non-targeting",
        "non targeting",
        "nontargeting",
        "ntc",
        "control",
        "none",
        "nan",
    }
)


def assert_not_sealed(path: Path) -> None:
    """Refuse sealed Jiang artifacts. Development A549 is not in this set."""

    name = path.name
    if name == "sealed_fold.json" or name.startswith(_SEALED_PREFIXES):
        raise DataError(f"refusing to open sealed artifact {name}")


def is_replogle_construct(value: str) -> bool:
    parts = value.split("_")
    if "non-targeting" in parts:
        return True
    if len(parts) < 4:
        return False
    # A few genome-wide rows end in ``nan`` instead of an Ensembl gene id.
    return parts[-1].startswith("ENSG") or parts[-1] == "nan"


def symbol_from_label(value: str) -> str:
    """Gene symbol from a plain symbol or a Replogle ``gene_transcript`` index."""

    text = str(value).strip()
    if is_replogle_construct(text):
        return parse_construct(text)
    return text


def read_official_symbols(path: Path) -> list[str]:
    """One column of gene or target symbols. A header name is not a symbol."""

    frame = pd.read_csv(path, header=None)
    values = [str(item).strip() for item in frame.iloc[:, 0].tolist()]
    if values and values[0] in _HEADER_SYMBOLS:
        values = values[1:]
    return [item for item in values if item]


def expression_symbols(var: pd.DataFrame) -> list[str]:
    """Measured genes. ``var_names`` on these files are Ensembl ids, not symbols."""

    if "gene_name" in var.columns:
        return [str(item) for item in var["gene_name"].tolist()]
    return [str(item) for item in var.index]


def collection_days_from_description(description_html: str) -> dict[str, Any]:
    """Read collection days from the Figshare article text. Absent phrases stay unknown."""

    text = " ".join(description_html.split())
    found = {
        "k562_gwps_day": 8 if "K562_gwps" in text and "day 8" in text else None,
        "k562_essential_day": 6 if "K562_essential" in text and "day 6" in text else None,
        "rpe1_essential_day": 7 if "rpe1" in text.lower() and "day 7" in text else None,
    }
    found["source"] = "figshare_article_description"
    found["stored_in_h5ad"] = False
    return found


def classify_perturbations(
    symbols: list[str],
    *,
    num_cells: np.ndarray,
    pct_expr: np.ndarray,
    energy_p: np.ndarray,
    is_control: np.ndarray,
    panel: list[str],
    expression_axis: list[str],
) -> dict[str, Any]:
    """Separate raw target presence from QC-valid and strong-response donors.

    The representative guide is the row with the most filtered cells. Ties keep
    the earliest row. Knockdown is the published ``-pct_expr``.
    """

    n = len(symbols)
    arrays = (num_cells, pct_expr, energy_p, is_control)
    if any(len(np.asarray(array)) != n for array in arrays):
        raise DataError("QC columns must have one value per observation")
    cells = np.asarray(num_cells, dtype=np.float64)
    published = np.asarray(pct_expr, dtype=np.float64)
    energy = np.asarray(energy_p, dtype=np.float64)
    control = np.asarray(is_control, dtype=bool)
    representative = _representative_rows(symbols, cells, control)
    records = []
    for symbol, row in representative.items():
        knockdown = -published[row] if np.isfinite(published[row]) else np.nan
        qc_valid = bool(np.isfinite(published[row]) and cells[row] >= QC_MIN_FILTERED_CELLS)
        strong = bool(
            qc_valid
            and np.isfinite(knockdown)
            and knockdown >= STRONG_KNOCKDOWN_FRACTION
            and np.isfinite(energy[row])
            and energy[row] < CONFIDENT_ENERGY_P
        )
        records.append(
            {
                "symbol": symbol,
                "row": row,
                "num_cells_filtered": float(cells[row]),
                "knockdown": None if not np.isfinite(knockdown) else float(knockdown),
                "energy_p": None if not np.isfinite(energy[row]) else float(energy[row]),
                "qc_valid": qc_valid,
                "strong_response": strong,
            }
        )
    by_symbol = {row["symbol"]: row for row in records}
    targeted = set(by_symbol)
    panel_set = set(panel)
    expressed = set(expression_axis)
    panel_targeted = sorted(panel_set & targeted)
    panel_expressed = sorted(panel_set & expressed)
    qc_symbols = sorted(symbol for symbol in panel_targeted if by_symbol[symbol]["qc_valid"])
    strong_symbols = sorted(
        symbol for symbol in panel_targeted if by_symbol[symbol]["strong_response"]
    )
    weak_symbols = sorted(set(panel_targeted) - set(qc_symbols))
    return {
        "n_observations": n,
        "n_control_rows": int(control.sum()),
        "n_raw_targets": len(targeted),
        "n_qc_valid_targets": sum(1 for row in records if row["qc_valid"]),
        "n_strong_response_targets": sum(1 for row in records if row["strong_response"]),
        "panel_count": len(panel_set),
        "panel_expression_axis_overlap": panel_expressed,
        "panel_expression_axis_count": len(panel_expressed),
        "panel_raw_targeted": panel_targeted,
        "panel_raw_targeted_count": len(panel_targeted),
        "panel_absent": sorted(panel_set - targeted),
        "panel_qc_valid": qc_symbols,
        "panel_qc_valid_count": len(qc_symbols),
        "panel_weak": weak_symbols,
        "panel_weak_count": len(weak_symbols),
        "panel_strong_response": strong_symbols,
        "panel_strong_response_count": len(strong_symbols),
        "panel_expressed_not_targeted": sorted(set(panel_expressed) - targeted),
        "panel_targeted_not_on_expression_axis": sorted(set(panel_targeted) - expressed),
        "qc_rule": {
            "representative_guide": "maximum num_cells_filtered, earliest row on ties",
            "qc_valid": (
                f"finite pct_expr and num_cells_filtered >= {QC_MIN_FILTERED_CELLS}"
            ),
            "strong_response": (
                "qc_valid and (-pct_expr) >= "
                f"{STRONG_KNOCKDOWN_FRACTION} and energy_test_p_value < {CONFIDENT_ENERGY_P}"
            ),
            "not_arc_efficacy_threshold": True,
            "mann_whitney_counts_not_used": (
                "The column is not confined to [0, 1], so it was not treated as a p-value."
            ),
        },
    }


def seen_unseen(
    essential_targets: set[str],
    gwps_targets: set[str],
    development_targets: set[str],
) -> dict[str, Any]:
    """Recompute Jiang development seen/unseen on the augmented training universe."""

    augmented = essential_targets | gwps_targets
    original_seen = development_targets & essential_targets
    augmented_seen = development_targets & augmented
    return {
        "n_essential_train_targets": len(essential_targets),
        "n_gwps_targets": len(gwps_targets),
        "n_augmented_train_targets": len(augmented),
        "n_development_targets": len(development_targets),
        "original_seen": len(original_seen),
        "original_unseen": len(development_targets - essential_targets),
        "augmented_seen": len(augmented_seen),
        "augmented_unseen": len(development_targets - augmented),
        "gained_seen_targets": sorted(augmented_seen - original_seen),
        "still_unseen_targets": sorted(development_targets - augmented),
        "sealed_contexts_opened": False,
    }


def expression_supervision(
    official_genes: set[str],
    essential_genes: set[str],
    gwps_genes: set[str],
) -> dict[str, int]:
    """Official genes with a measured training expression axis before and after GWPS."""

    before = official_genes & essential_genes
    gained = (official_genes & gwps_genes) - before
    return {
        "official_gene_count": len(official_genes),
        "supervised_before": len(before),
        "newly_supervised_expression_genes": len(gained),
        "supervised_after": len(before | gained),
    }


def decide_c04b(
    *,
    checksum_ok: bool,
    labels_ok: bool,
    raw_panel_overlap: int,
    essential_targeted_overlap: int,
    paired_targets: int | None,
    mean_paired_delta: float | None,
    fraction_targets_improved: float | None,
) -> dict[str, Any]:
    """Preregistered gate. A positive proxy does not replace the untouched C05 path.

    GO requires a checksum, interpretable labels, more raw panel coverage than the
    essential screen, at least 30 paired development targets, a positive mean
    template-removed Pearson delta, and improvement on at least half of those
    targets. Otherwise the submission path stays deferred.
    """

    if not checksum_ok:
        return {
            "decision": "BLOCKED",
            "challenger": "BLOCKED",
            "reason": "GWPS checksum or byte size does not match the live Figshare file.",
        }
    if not labels_ok:
        return {
            "decision": "BLOCKED",
            "challenger": "BLOCKED",
            "reason": "Perturbation labels could not be read from the obs index.",
        }
    coverage_added = raw_panel_overlap > essential_targeted_overlap
    measured = (
        paired_targets is not None
        and mean_paired_delta is not None
        and fraction_targets_improved is not None
    )
    if (
        coverage_added
        and measured
        and paired_targets >= 30
        and mean_paired_delta > 0
        and fraction_targets_improved >= 0.5
    ):
        return {
            "decision": "GO",
            "challenger": "GO",
            "reason": (
                "Checksum, labels, and panel coverage pass, and the registered "
                "same-target retrieval improved template-removed Pearson on the "
                "fixed Jiang A549 development fold. The original essential-only "
                "path, sealed folds, and count decoder stay unchanged."
            ),
        }
    if not measured:
        return {
            "decision": "DEFER",
            "challenger": "QUEUED",
            "reason": (
                "Coverage is recorded, but a paired development comparison was not "
                "accepted. Integrating GWPS into the submission path before that "
                "comparison would threaten the first valid entry."
            ),
        }
    return {
        "decision": "DEFER",
        "challenger": "DEFER",
        "reason": (
            "GWPS adds raw target labels, but the preregistered A549 retrieval "
            "comparison did not improve template-removed Pearson on at least half "
            "of the paired targets. The essential-only path stays the baseline."
        ),
    }


def _representative_rows(
    symbols: list[str],
    cells: np.ndarray,
    control: np.ndarray,
) -> dict[str, int]:
    best: dict[str, tuple[float, int]] = {}
    for index, symbol in enumerate(symbols):
        if control[index] or symbol.casefold() in _NON_TARGETS:
            continue
        cell_count = float(cells[index]) if np.isfinite(cells[index]) else -1.0
        current = best.get(symbol)
        better = current is None or cell_count > current[0]
        tie = current is not None and cell_count == current[0] and index < current[1]
        if better or tie:
            best[symbol] = (cell_count, index)
    return {symbol: row for symbol, (_, row) in best.items()}
