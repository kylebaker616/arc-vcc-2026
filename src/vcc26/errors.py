"""Shared exception types. Compliance failures are fail-closed."""

from __future__ import annotations


class VCCError(Exception):
    """Base error for contract and compliance checks."""


class ContractError(VCCError):
    """A prediction or phase contract was violated."""


class ComplianceError(VCCError):
    """A permission check failed closed."""

    def __init__(self, message: str, *, violations: tuple[str, ...] = ()) -> None:
        super().__init__(message)
        self.violations = violations


class LeakageError(ComplianceError):
    """Inference was asked to read an experimental perturbation response."""


class InspectError(VCCError):
    """A control bundle failed a shape check or a memory guard."""


class FinalControlsDownloadRefused(InspectError):
    """Final-phase controls are not downloaded before the organizer release date."""


class DataError(VCCError):
    """A public training table failed a shape, license, or leakage check."""
