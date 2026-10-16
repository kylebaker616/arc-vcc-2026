"""Repository command line. Train and predict are dispatched as separate processes."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from vcc26.compliance.permissions import check_permissions, default_permissions_path
from vcc26.environment import apply_local_thread_caps, fingerprint
from vcc26.errors import VCCError


def _cmd_check_permissions(args: argparse.Namespace) -> int:
    check_permissions(path=args.config)
    print("permissions ok")
    return 0


def _cmd_fingerprint(_args: argparse.Namespace) -> int:
    print(json.dumps(fingerprint(), indent=2, sort_keys=True))
    return 0


def _cmd_train(args: argparse.Namespace) -> int:
    from vcc26.pipeline.train import run_train

    return run_train(response=args.response, permissions=args.config)


def _cmd_predict(args: argparse.Namespace) -> int:
    from vcc26.pipeline.predict import run_predict

    return run_predict(response=args.response, permissions=args.config)


def _cmd_inspect_controls(args: argparse.Namespace) -> int:
    apply_local_thread_caps()
    from vcc26.io.controls import (
        build_control_stats_cache,
        build_source_manifest,
        inspect_controls,
        write_public_json,
    )

    report = inspect_controls(
        args.bundle,
        sample_cells=args.sample_cells,
        chunk_rows=args.chunk_rows,
        progress=print,
    )
    write_public_json(args.out, report)
    if args.manifest_out is not None:
        write_public_json(args.manifest_out, build_source_manifest(report))
    if args.cache is not None:
        write_public_json(args.cache, build_control_stats_cache(report))
    if args.step_out is not None:
        from vcc26.io.step_c01 import write_c01

        write_c01(
            args.step_out,
            report,
            repo=Path.cwd(),
            inspect_command={
                "command": (
                    "vcc26 inspect-controls --bundle ${VCC_DATA_ROOT} "
                    f"--out {args.out} --manifest-out {args.manifest_out} "
                    f"--cache {args.cache} --step-out {args.step_out}"
                ),
                "exit_code": 0 if report["status"] != "fail" else 1,
                "outcome": (
                    f"status={report['status']} stage={report['stage']} "
                    f"warnings={len(report['warnings'])} "
                    f"peak_rss_bytes={report['memory']['peak_rss_bytes']} "
                    f"duration_s={report['duration_s']} "
                    f"memory_limits_respected={report['memory']['limits_respected']}"
                ),
            },
        )
    print(
        f"inspected {report['stage']} contexts={','.join(report['context_labels'])} "
        f"warnings={len(report['warnings'])} "
        f"memory_limits_respected={report['memory']['limits_respected']}"
    )
    return 0 if report["status"] != "fail" else 1


def _cmd_assay_controls(args: argparse.Namespace) -> int:
    apply_local_thread_caps()
    from vcc26.io.assay import audit_controls, scientific_document, write_controls_summary_csv
    from vcc26.io.controls import write_public_json

    report = audit_controls(args.bundle, chunk_rows=args.chunk_rows, progress=print)
    document = scientific_document(report)
    write_public_json(args.json_out, document)
    write_controls_summary_csv(args.csv_out, document)
    if args.step_out is not None:
        from vcc26.io.step_c01a import write_c01a

        step_alias = args.step_out.as_posix()
        write_c01a(
            args.step_out,
            report,
            repo=Path.cwd(),
            summary_json=args.json_out,
            summary_csv=args.csv_out,
            assay_command={
                "command": (
                    "vcc26 assay-controls "
                    f"--bundle {report['source_root_alias']} "
                    f"--json-out {args.json_out.as_posix()} "
                    f"--csv-out {args.csv_out.as_posix()} "
                    f"--step-out {step_alias}"
                ),
                "exit_code": 0 if report["status"] != "fail" else 1,
                "outcome": (
                    f"status={report['status']} "
                    f"warnings={len(report['warnings'])} "
                    f"missing_fields={len(report['missing_fields'])} "
                    f"peak_rss_bytes={report['resources']['peak_rss_bytes']} "
                    f"duration_s={report['resources']['duration_s']} "
                    f"memory_limits_respected={report['resources']['limits_respected']}"
                ),
            },
        )
    print(
        f"assay {report['stage']} contexts={','.join(report['context_labels'])} "
        f"status={report['status']} warnings={len(report['warnings'])} "
        f"missing_fields={len(report['missing_fields'])} "
        f"memory_limits_respected={report['resources']['limits_respected']}"
    )
    return 0 if report["status"] != "fail" else 1


def _cmd_smoke(args: argparse.Namespace) -> int:
    apply_local_thread_caps()
    if args.fixture != "tiny":
        raise VCCError("C02 defines only the tiny fixture")
    from vcc26.fixture.smoke import run_tiny_smoke
    from vcc26.io.controls import write_public_json

    health = run_tiny_smoke(
        out_dir=args.out,
        seed=args.seed,
        out_label=args.out_label,
        available_bytes=args.available_bytes,
        measure_available=args.available_bytes is None,
    )
    write_public_json(args.health_out, health)
    print(
        f"smoke fixture=tiny status={health['status']} "
        f"reproducible={health['reproducible']} "
        f"nnz={health['matrix']['nnz']} "
        f"vcc_sample_ran={health['vcc_sample']['ran']} "
        f"official_submission={health['official_submission']}"
    )
    return 0 if health["status"] != "fail" else 1


def _cmd_runpod_preflight(args: argparse.Namespace) -> int:
    from vcc26.io.step_c03 import write_c03

    document = write_c03(
        args.out,
        repo=Path.cwd(),
        with_pytest=args.with_pytest,
        remote_health_path=args.remote_health,
    )
    bill = document["bill"]["scenarios"]["c03_bootstrap"]
    print(
        f"runpod-preflight status={document['status']} "
        f"local_bootstrap_ready={document['local_bootstrap_ready']} "
        f"remote_worker_healthy={document['remote_worker_healthy']} "
        f"owner_approval={document['owner_approval']['status']} "
        f"projected_c03_total_usd={bill['total_usd']} "
        f"pod_created_by_agent=False"
    )
    return 0 if document["local_bootstrap_ready"] else 1


def _cmd_validate_contract(args: argparse.Namespace) -> int:
    apply_local_thread_caps()
    from vcc26.io.contract_check import validate_contract
    from vcc26.io.controls import write_public_json

    report = validate_contract(source_manifest=args.manifest, bundle=args.bundle)
    write_public_json(args.out, report)
    print(
        f"validate-contract status={report['status']} "
        f"issues={len(report['issues'])} "
        f"model_cells_constructed={report['model_cells_constructed']} "
        f"h5ad_opened={report['h5ad_opened']} "
        f"live_bundle_checked={report['live_bundle_checked']}"
    )
    return 0 if report["status"] != "fail" else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="vcc26")
    sub = parser.add_subparsers(dest="command", required=True)

    check = sub.add_parser("check-permissions", help="Fail closed on the permissions file.")
    check.add_argument("--config", type=Path, default=default_permissions_path())
    check.set_defaults(func=_cmd_check_permissions)

    ident = sub.add_parser("fingerprint", help="Print Python, OS, and architecture.")
    ident.set_defaults(func=_cmd_fingerprint)

    train = sub.add_parser("train", help="Training process boundary. Does not fit a model in C00.")
    train.add_argument("--response", default=None)
    train.add_argument("--config", type=Path, default=default_permissions_path())
    train.set_defaults(func=_cmd_train)

    predict = sub.add_parser("predict", help="Inference process boundary. Writes no cells in C00.")
    predict.add_argument("--response", default=None)
    predict.add_argument("--config", type=Path, default=default_permissions_path())
    predict.set_defaults(func=_cmd_predict)

    inspect = sub.add_parser(
        "inspect-controls",
        help="Hash a control bundle and summarize it in backed CSR chunks.",
    )
    inspect.add_argument("--bundle", type=Path, required=True)
    inspect.add_argument("--out", type=Path, required=True)
    inspect.add_argument("--manifest-out", type=Path, default=None)
    inspect.add_argument("--cache", type=Path, default=None)
    inspect.add_argument("--step-out", type=Path, default=None)
    inspect.add_argument("--sample-cells", type=int, default=64)
    inspect.add_argument("--chunk-rows", type=int, default=128)
    inspect.set_defaults(func=_cmd_inspect_controls)

    assay = sub.add_parser(
        "assay-controls",
        help="Measure NTC depth, sparsity, gene order, and guide fields in CSR chunks.",
    )
    assay.add_argument("--bundle", type=Path, required=True)
    assay.add_argument("--json-out", type=Path, required=True)
    assay.add_argument("--csv-out", type=Path, required=True)
    assay.add_argument("--step-out", type=Path, default=None)
    assay.add_argument("--chunk-rows", type=int, default=128)
    assay.set_defaults(func=_cmd_assay_controls)

    smoke = sub.add_parser(
        "smoke",
        help="Run the tiny engineering fixture. This does not train an official model.",
    )
    smoke.add_argument("--fixture", required=True, choices=("tiny",))
    smoke.add_argument("--out", type=Path, required=True)
    smoke.add_argument("--health-out", type=Path, required=True)
    smoke.add_argument("--out-label", default="artifacts/fixtures/tiny")
    smoke.add_argument("--seed", type=int, default=0)
    smoke.add_argument("--available-bytes", type=int, default=None)
    smoke.set_defaults(func=_cmd_smoke)

    contract = sub.add_parser(
        "validate-contract",
        help="Check the official gene and target panel without building model cells.",
    )
    contract.add_argument("--manifest", type=Path, required=True)
    contract.add_argument("--bundle", type=Path, default=None)
    contract.add_argument("--out", type=Path, required=True)
    contract.set_defaults(func=_cmd_validate_contract)

    preflight = sub.add_parser(
        "runpod-preflight",
        help="Write the C03 resource bill and local bootstrap checks. Does not provision.",
    )
    preflight.add_argument("--out", type=Path, default=Path("reports/steps/C03.json"))
    preflight.add_argument("--with-pytest", action="store_true")
    preflight.add_argument("--remote-health", type=Path, default=None)
    preflight.set_defaults(func=_cmd_runpod_preflight)

    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except VCCError as exc:
        print(exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
