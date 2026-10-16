"""In-memory per-context response tables and their compact on-disk form."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from vcc26.data.hashing import bytes_hash, file_hash
from vcc26.errors import DataError


@dataclass
class ResponseTable:
    """One cell context. ``logfc`` uses NaN where that gene was not measured."""

    dataset_id: str
    context_id: str
    cell_line: str
    source_role: str
    license_id: str
    license_status: str
    modality: str
    source_assay: str
    flex: bool
    control_method: str
    response_representation: str
    de_method: str | None
    genes: tuple[str, ...]
    target_gene: tuple[str, ...]
    guide_id: tuple[str, ...]
    condition_id: tuple[str, ...]
    batch_label: tuple[str, ...]
    knockdown_efficiency_observed_or_null: np.ndarray
    median_umi: np.ndarray
    cell_count: np.ndarray
    detection_rate: np.ndarray
    logfc: np.ndarray
    modalities_combined: bool = False
    independent_context: bool = True
    notes: str = ""

    def __post_init__(self) -> None:
        n_obs = len(self.target_gene)
        if n_obs == 0 or len(self.genes) == 0:
            raise DataError(f"{self.context_id} has no observations or no genes")
        fields = (
            self.guide_id,
            self.condition_id,
            self.batch_label,
        )
        if any(len(field) != n_obs for field in fields):
            raise DataError(f"{self.context_id} observation fields disagree")
        for name in (
            "knockdown_efficiency_observed_or_null",
            "median_umi",
            "cell_count",
            "detection_rate",
        ):
            value = getattr(self, name)
            if np.asarray(value).shape != (n_obs,):
                raise DataError(f"{self.context_id} {name} must have one value per observation")
        matrix = np.asarray(self.logfc)
        if matrix.shape != (n_obs, len(self.genes)):
            raise DataError(f"{self.context_id} logfc shape does not match observations and genes")
        if self.modalities_combined:
            raise DataError("modalities_combined must stay false")
        if self.modality != "CRISPRi":
            raise DataError(f"{self.context_id} modality must stay CRISPRi in this step")
        object.__setattr__(self, "logfc", np.array(matrix, dtype=np.float32, copy=True))

    @property
    def n_observations(self) -> int:
        return len(self.target_gene)

    @property
    def targets(self) -> tuple[str, ...]:
        return tuple(sorted(set(self.target_gene)))

    def target_mean_logfc(
        self,
        *,
        exclude: frozenset[str] = frozenset(),
    ) -> tuple[tuple[str, ...], np.ndarray]:
        """Mean logFC across guides of one target. Excluded targets are omitted."""

        chosen = [target for target in self.targets if target not in exclude]
        if not chosen:
            raise DataError(f"{self.context_id} has no targets left after the exclusion")
        rows = []
        for target in chosen:
            positions = [index for index, name in enumerate(self.target_gene) if name == target]
            block = self.logfc[positions].astype(np.float64)
            with np.errstate(all="ignore"):
                rows.append(np.nanmean(block, axis=0))
        return tuple(chosen), np.vstack(rows)

    def write(self, directory: Path) -> dict[str, Any]:
        directory.mkdir(parents=True, exist_ok=True)
        npz_path = directory / f"{self.context_id}.logfc.npz"
        parquet_path = directory / f"{self.context_id}.obs.parquet"
        payload = {
            "logfc": self.logfc,
            "genes": np.asarray(self.genes),
            "target_gene": np.asarray(self.target_gene),
            "guide_id": np.asarray(self.guide_id),
        }
        np.savez_compressed(npz_path, **payload)
        table = pa.table(
            {
                "dataset_id": [self.dataset_id] * self.n_observations,
                "context_id": [self.context_id] * self.n_observations,
                "target_gene": list(self.target_gene),
                "guide_id": list(self.guide_id),
                "condition_id": list(self.condition_id),
                "batch_label": list(self.batch_label),
                "source_assay": [self.source_assay] * self.n_observations,
                "guide_id_recorded": list(self.guide_id),
                "knockdown_efficiency_observed_or_null": self.knockdown_efficiency_observed_or_null,
                "median_umi": self.median_umi,
                "cell_count": self.cell_count,
                "control_method": [self.control_method] * self.n_observations,
                "modalities_combined": [False] * self.n_observations,
                "detection_rate": self.detection_rate,
                "de_method": [self.de_method or ""] * self.n_observations,
            }
        )
        pq.write_table(table, parquet_path)
        matrix_hash = file_hash(npz_path)
        return {
            "context_id": self.context_id,
            "npz": npz_path.name,
            "parquet": parquet_path.name,
            "npz_sha256": matrix_hash,
            "parquet_sha256": file_hash(parquet_path),
            "npz_bytes": npz_path.stat().st_size,
            "parquet_bytes": parquet_path.stat().st_size,
            "logfc_sha256": bytes_hash(self.logfc.tobytes()),
        }
