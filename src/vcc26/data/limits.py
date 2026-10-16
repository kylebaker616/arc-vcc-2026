"""Acquisition caps. Files above 10 GB wait for an explicit human confirmation."""

from __future__ import annotations

from vcc26.errors import DataError

CONFIRM_ABOVE_BYTES = 10 * 1024**3
DENSE_FULL_READ_MAX_BYTES = 512 * 1024**2


def assert_download_allowed(num_bytes: int, *, confirmed: bool, label: str) -> None:
    if num_bytes < 0:
        raise DataError(f"{label} has a negative size")
    if num_bytes > CONFIRM_ABOVE_BYTES and not confirmed:
        raise DataError(
            f"{label} is {num_bytes} bytes, above {CONFIRM_ABOVE_BYTES}; "
            "human confirmation is required before this download"
        )
