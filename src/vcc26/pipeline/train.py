"""Training process. Experimental response roles are accepted and not opened in C00."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from vcc26.compliance.permissions import check_permissions, default_permissions_path
from vcc26.errors import ComplianceError, LeakageError
from vcc26.pipeline.boundaries import DataRef, assert_train_inputs

PROCESS = "train"
ACCEPTS_EXPERIMENTAL_RESPONSE_INPUTS = True


def run_train(*, response: str | None, permissions: Path) -> int:
    refs: list[DataRef] = []
    if response:
        refs.append(DataRef("experimental_perturbation_response", response))
    check_permissions(path=permissions)
    if refs:
        assert_train_inputs(refs)
    print("train boundary ok; no fit performed")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="vcc26.pipeline.train")
    parser.add_argument(
        "--response",
        default=None,
        help="Training-only response path. Not opened in C00.",
    )
    parser.add_argument("--permissions", type=Path, default=default_permissions_path())
    args = parser.parse_args(argv)
    try:
        return run_train(response=args.response, permissions=args.permissions)
    except (ComplianceError, LeakageError) as exc:
        print(exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
