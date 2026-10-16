"""Inference process. Experimental perturbation-response files are refused before any read."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from vcc26.compliance.permissions import check_permissions, default_permissions_path
from vcc26.errors import ComplianceError, LeakageError
from vcc26.pipeline.boundaries import DataRef, default_inference_refs, screen_inference_inputs

PROCESS = "inference"
ACCEPTS_EXPERIMENTAL_RESPONSE_INPUTS = False


def run_predict(*, response: str | None, permissions: Path) -> int:
    refs = list(default_inference_refs())
    if response:
        refs.append(DataRef("experimental_perturbation_response", response))
    check_permissions(path=permissions)
    screen_inference_inputs(refs)
    print("inference boundary ok; no cells written")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="vcc26.pipeline.predict")
    parser.add_argument(
        "--response",
        default=None,
        help="Refused. Final prediction cannot read experimental perturbation responses.",
    )
    parser.add_argument("--permissions", type=Path, default=default_permissions_path())
    args = parser.parse_args(argv)
    try:
        return run_predict(response=args.response, permissions=args.permissions)
    except (ComplianceError, LeakageError) as exc:
        print(exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
