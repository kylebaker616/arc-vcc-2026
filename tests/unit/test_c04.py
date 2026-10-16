from __future__ import annotations

import json
import zipfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from vcc26.data.anndata_adapter import refuse_rds
from vcc26.data.assemble import run_scientific_build
from vcc26.data.families import load_family_map, select_blocked_family
from vcc26.data.folds import assert_split_unit
from vcc26.data.jiang_de import load_jiang_contexts
from vcc26.data.limits import CONFIRM_ABOVE_BYTES, assert_download_allowed
from vcc26.data.programs import fit_train_projection
from vcc26.data.replogle_bulk import load_replogle_bulk
from vcc26.data.tables import ResponseTable
from vcc26.data.transforms import align_to_axis, apply_missing_mask, log2_fc, row_cpm
from vcc26.errors import DataError
from vcc26.inference.leakage import static_inference_graph


def test_unmeasured_genes_stay_missing() -> None:
    values = np.array([0.0, 5.0, 0.0])
    masked = apply_missing_mask(values, np.array([True, False, True]))
    assert masked[0] == 0.0
    assert np.isnan(masked[1])
    assert masked[2] == 0.0
    aligned = align_to_axis(np.array([1.0, 2.0]), ("A", "B"), ("B", "C", "A"))
    assert aligned[0] == 2.0
    assert np.isnan(aligned[1])
    assert aligned[2] == 1.0


def test_cpm_logfc_uses_measured_denominator() -> None:
    counts = np.array([[10.0, 0.0], [0.0, 10.0]])
    cpm = row_cpm(counts)
    assert cpm[0, 0] == pytest.approx(1_000_000.0)
    change = log2_fc(cpm[1], cpm[0])
    assert change[0] < 0
    assert change[1] > 0
    with pytest.raises(DataError, match="finite"):
        row_cpm(np.array([[np.nan, 1.0]]))


def test_download_above_10gb_requires_confirmation() -> None:
    with pytest.raises(DataError, match="human confirmation"):
        assert_download_allowed(CONFIRM_ABOVE_BYTES + 1, confirmed=False, label="h1")
    assert_download_allowed(CONFIRM_ABOVE_BYTES + 1, confirmed=True, label="h1")


def test_rds_is_not_parsed(tmp_path: Path) -> None:
    path = tmp_path / "cells.rds"
    path.write_bytes(b"not-counts")
    with pytest.raises(DataError, match="RDS"):
        refuse_rds(path)


def test_cell_split_is_refused() -> None:
    with pytest.raises(DataError, match="whole cell contexts"):
        assert_split_unit("cell")


def test_replogle_bulk_keeps_published_knockdown_and_drops_controls(tmp_path: Path) -> None:
    path = _write_bulk(tmp_path / "bulk.h5ad")
    table = load_replogle_bulk(
        path,
        dataset_id="replogle2022-k562-essential-raw-bulk",
        context_id="replogle_k562_essential",
        cell_line="K562",
    )
    assert table.modalities_combined is False
    assert table.targets == ("GENE1",)
    assert table.knockdown_efficiency_observed_or_null[0] == pytest.approx(0.8)
    assert np.isnan(table.median_umi).all()
    assert table.de_method is None
    assert table.logfc.shape == (1, 2)
    assert table.logfc[0, 0] < 0
    assert table.logfc[0, 1] > 0


def test_jiang_na_is_missing_and_k562_is_not_independent(tmp_path: Path) -> None:
    path = _write_jiang(tmp_path / "de.zip")
    tables = load_jiang_contexts(path)
    by_id = {table.context_id: table for table in tables}
    assert by_id["jiang_k562"].independent_context is False
    assert by_id["jiang_a549"].independent_context is True
    assert np.isnan(by_id["jiang_a549"].logfc[0, 1])
    assert by_id["jiang_a549"].logfc[0, 0] == pytest.approx(1.0)
    assert np.isnan(by_id["jiang_a549"].knockdown_efficiency_observed_or_null).all()
    assert by_id["jiang_a549"].modalities_combined is False


def test_folds_hold_out_a_whole_context_and_seal_the_rest(tmp_path: Path) -> None:
    tables = _prototype_tables()
    family = {"GENE1": "Zinc fingers", "GENE2": "Zinc fingers", "GENE3": "Zinc fingers"}
    blocked_name, blocked = select_blocked_family(family, {"GENE1", "GENE2", "GENE3", "ONLY_RPE"})
    assert blocked_name == "Zinc fingers"
    result = run_scientific_build(
        tables,
        processed_dir=tmp_path / "processed",
        report_dir=tmp_path / "reports",
        family_path=_family_file(tmp_path, family),
        source_files=[],
    )
    folds = json.loads((tmp_path / "reports" / "folds.json").read_text(encoding="utf-8"))
    whole = folds["folds"][0]
    assert whole["split_unit"] == "context"
    assert whole["test_contexts"] == ["jiang_a549"]
    assert "replogle_k562_essential" not in whole["test_contexts"]
    assert "jiang_k562" in folds["excluded_not_independent"]
    assert folds["sealed"]["inspected_for_selection"] is False
    assert "targets" not in folds["sealed"]
    sealed = json.loads((tmp_path / "processed" / "sealed_fold.json").read_text(encoding="utf-8"))
    assert sealed["contexts"] == ["jiang_mcf7"]
    assert result["holdout_labels_in_training"] is False
    donor_path = tmp_path / "reports" / "donor_response_memory_manifest.csv"
    donor = donor_path.read_text(encoding="utf-8")
    assert "jiang_a549" not in donor
    assert "replogle_k562_essential" in donor
    projection = np.load(tmp_path / "processed" / "projection_dev_never_trained_target.npz")
    assert "GENE1" not in set(projection["row_targets"])
    assert blocked <= {"GENE1", "GENE2", "GENE3"}


def test_family_file_without_a_grant_is_ignored(tmp_path: Path) -> None:
    path = tmp_path / "groups.tsv"
    path.write_text("symbol\tgene_group\nTP53\tTumor suppressors\n", encoding="utf-8")
    mapping, status = load_family_map(path)
    assert mapping == {}
    assert status == "blocked_license_not_stated"


def test_projection_refuses_holdout_context(tmp_path: Path) -> None:
    tables = _prototype_tables()
    with pytest.raises(DataError, match="non-training"):
        fit_train_projection(
            tables,
            ("jiang_a549",),
            exclude_targets=frozenset(),
            out_path=tmp_path / "bad.npz",
        )


def test_inference_does_not_reach_response_tables() -> None:
    graph = static_inference_graph()
    assert graph["passed"] is True
    assert "vcc26.data" in graph["banned_modules"]


def _write_bulk(path: Path) -> Path:
    counts = np.array(
        [
            [10.0, 0.0],
            [0.0, 10.0],
            [10.0, 0.0],
        ],
        dtype=np.float32,
    )
    obs = pd.DataFrame(
        {
            "core_control": [True, False, True],
            "num_cells_filtered": [20, 30, 22],
            "UMI_count_unfiltered": [1000.0, 1100.0, 900.0],
            "pct_expr": [0.0, -0.8, 0.0],
        },
        index=[
            "1_non-targeting_non-targeting_non-targeting",
            "2_GENE1_P1_ENSG00000000001",
            "3_non-targeting_non-targeting_non-targeting",
        ],
    )
    var = pd.DataFrame(
        {"gene_name": ["GENE1", "GENE2"]},
        index=["ENSG00000000001", "ENSG00000000002"],
    )
    ad.AnnData(counts, obs=obs, var=var).write_h5ad(path)
    return path


def _write_jiang(path: Path) -> Path:
    body = "\n".join(
        [
            "gene_ID log2FC_A549 log2FC_K562",
            "GENE1 1.0 NA",
            "GENE2 NA 2.0",
            "",
        ]
    )
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr(
            "DE_results_all_pathway/Parse_IFNG/STAT1_IFNG_pathway_DE_results.txt",
            body,
        )
    return path


def _family_file(tmp_path: Path, mapping: dict[str, str]) -> Path:
    path = tmp_path / "families.tsv"
    lines = [
        "# license: No restrictions are imposed on access to, or use of, the data.",
        "symbol\tgene_group",
    ]
    lines.extend(f"{symbol}\t{family}" for symbol, family in mapping.items())
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _table(
    context_id: str,
    cell_line: str,
    role: str,
    targets: tuple[str, ...],
    *,
    independent: bool = True,
    genes: tuple[str, ...] = ("GENE1", "GENE2", "GENE3", "ONLY_RPE"),
) -> ResponseTable:
    n_obs = len(targets)
    logfc = np.zeros((n_obs, len(genes)), dtype=np.float32)
    return ResponseTable(
        dataset_id="fixture",
        context_id=context_id,
        cell_line=cell_line,
        source_role=role,
        license_id="CC-BY-4.0",
        license_status="clear",
        modality="CRISPRi",
        source_assay="fixture",
        flex=False,
        control_method="fixture",
        response_representation="fixture",
        de_method=None,
        genes=genes,
        target_gene=targets,
        guide_id=tuple(f"{context_id}|{target}" for target in targets),
        condition_id=tuple("" for _ in targets),
        batch_label=tuple("" for _ in targets),
        knockdown_efficiency_observed_or_null=np.full(n_obs, np.nan),
        median_umi=np.full(n_obs, np.nan),
        cell_count=np.full(n_obs, 10.0),
        detection_rate=np.full(n_obs, 1.0),
        logfc=logfc,
        independent_context=independent,
    )


def _prototype_tables() -> list[ResponseTable]:
    shared = ("GENE1", "GENE2", "GENE3", "KEEP")
    return [
        _table(
            "replogle_k562_essential",
            "K562",
            "response_supervision",
            ("GENE1", "GENE2", "GENE3", "KEEP"),
            genes=shared,
        ),
        _table(
            "replogle_rpe1_essential",
            "RPE1",
            "response_supervision",
            ("GENE1", "GENE2", "GENE3", "KEEP"),
            genes=shared,
        ),
        _table("jiang_a549", "A549", "context_transfer", ("GENE1", "NOVEL")),
        _table("jiang_mcf7", "MCF7", "context_transfer", ("GENE2",)),
        _table(
            "jiang_k562",
            "K562",
            "same_cell_line_not_independent",
            ("GENE1",),
            independent=False,
        ),
    ]
