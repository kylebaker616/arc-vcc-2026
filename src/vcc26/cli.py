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
        owner_approved=args.owner_approved,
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


def _cmd_build_c04(args: argparse.Namespace) -> int:
    apply_local_thread_caps()
    from vcc26.io.step_c04 import write_c04

    document = write_c04(
        args.step_out,
        repo=Path.cwd(),
        replogle_k562=args.replogle_k562,
        replogle_rpe1=args.replogle_rpe1,
        jiang_zip=args.jiang_de,
        h1_zip=args.h1_zip,
        processed_dir=args.processed_dir,
        report_dir=args.report_dir,
        family_path=args.family_path,
        acquire_families=not args.skip_family_download,
    )
    print(
        f"build-c04 status={document['status']} "
        f"scientific_gate={document['scientific_gate']} "
        f"train_contexts={document['n_training_contexts']} "
        f"holdout_contexts={document['n_development_holdout_contexts']} "
        f"sealed_contexts={document['n_sealed_contexts']} "
        f"mol_z={document['mol_z_status']} "
        f"pie={document['pie_status']} "
        f"h1_in_training={document['h1_in_training']}"
    )
    return 0 if document["status"] == "pass" else 1


def _cmd_train_c05(args: argparse.Namespace) -> int:
    apply_local_thread_caps()
    from vcc26.io.step_c05 import write_c05

    panel = args.panel
    if panel is None:
        from os import environ

        root = environ.get("VCC_DATA_ROOT", "/workspace/vcc-data")
        panel = Path(root) / "pert_counts.csv"
    command = (
        "uv run vcc26 train-c05 "
        f"--processed-dir {args.processed_dir} "
        f"--checkpoint-dir {args.checkpoint_dir} "
        f"--report-dir {args.report_dir} "
        f"--gwps {args.gwps} "
        f"--panel {panel} "
        f"--step-out {args.step_out}"
    )
    document = write_c05(
        args.step_out,
        repo=Path.cwd(),
        processed_dir=args.processed_dir,
        checkpoint_dir=args.checkpoint_dir,
        report_dir=args.report_dir,
        gwps_path=args.gwps,
        panel_path=panel,
        command=command,
    )
    seen = _stratum_mean(document, "seen")
    unseen = _stratum_mean(document, "unseen")
    audit = document["c04b_grouping_audit"]
    print(
        f"train-c05 status={document['status']} "
        f"scientific_gate={document['scientific_gate']} "
        f"checkpoint={document['checkpoint']['path']} "
        f"weights_sha256={document['checkpoint']['weights_sha256']} "
        f"seen_residual_pearson={seen} "
        f"unseen_residual_pearson={unseen} "
        f"grouped_loo={audit.get('grouped_k562_protocol', {}).get('mean_residual_pearson')} "
        f"gwps_promoted={document['gwps_challenger']['promoted']} "
        f"sealed_opened={document['sealed']['opened_for_selection']}"
    )
    return 0 if document["status"] == "pass" else 1


def _cmd_decode_c06(args: argparse.Namespace) -> int:
    apply_local_thread_caps()
    from vcc26.io.step_c06 import default_bundle, write_c06

    bundle = args.bundle if args.bundle is not None else default_bundle()
    command = (
        "uv run vcc26 decode-c06 "
        f"--checkpoint {args.checkpoint} "
        f"--bundle {bundle} "
        f"--processed-dir {args.processed_dir} "
        f"--out-dir {args.out_dir} "
        f"--step-out {args.step_out} "
        f"--seed {args.seed}"
    )
    if args.allow_fixture:
        command += " --allow-fixture"
    document = write_c06(
        args.step_out,
        repo=Path.cwd(),
        checkpoint_path=args.checkpoint,
        bundle=bundle,
        processed_dir=args.processed_dir,
        out_dir=args.out_dir,
        command=command,
        seed=args.seed,
        allow_fixture=args.allow_fixture,
        max_contexts=args.max_contexts,
        max_targets=args.max_targets,
        cells_per_target=args.cells_per_target,
        diagnostic_cells=args.diagnostic_cells,
    )
    distribution = document.get("count_distribution_blocker")
    print(
        f"decode-c06 status={document['status']} "
        f"ready_for_c07={document.get('ready_for_c07')} "
        f"ready_for_c08={document.get('ready_for_c08')} "
        f"packaging_blocker={document.get('packaging_blocker')} "
        f"count_distribution_measured="
        f"{None if not isinstance(distribution, dict) else distribution.get('measured')} "
        f"w1_refit={document.get('w1_refit')} "
        f"official_scores_claimed={document.get('official_scores_claimed')}"
    )
    return 0 if document["status"] == "pass" else 1


def _stratum_mean(document: dict[str, object], stratum: str) -> object:
    summaries = document["proxy_evaluation"]["summaries"]  # type: ignore[index]
    for row in summaries:
        if row["model"] == "W1" and row["stratum"] == stratum:
            return row["residual_pearson_mean"]
    return None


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
    preflight.add_argument(
        "--owner-approved",
        action="store_true",
        help="Record that the owner already provisioned this pod. Does not create or pay for one.",
    )
    preflight.set_defaults(func=_cmd_runpod_preflight)

    c04 = sub.add_parser(
        "build-c04",
        help="Build licensed CRISPRi response tables and whole-context folds.",
    )
    c04.add_argument("--replogle-k562", type=Path, required=True)
    c04.add_argument("--replogle-rpe1", type=Path, required=True)
    c04.add_argument("--jiang-de", type=Path, required=True)
    c04.add_argument("--h1-zip", type=Path, default=None)
    c04.add_argument("--processed-dir", type=Path, default=Path("data/processed/c04"))
    c04.add_argument("--report-dir", type=Path, default=Path("reports"))
    c04.add_argument("--family-path", type=Path, default=Path("data/raw/hgnc_complete_set.txt"))
    c04.add_argument("--step-out", type=Path, default=Path("reports/steps/C04.json"))
    c04.add_argument(
        "--skip-family-download",
        action="store_true",
        help="Do not fetch HGNC groups. Family blocking stays unavailable without a local file.",
    )
    c04.set_defaults(func=_cmd_build_c04)

    c05 = sub.add_parser(
        "train-c05",
        help="Fit the essential-only W1 baseline. Does not open sealed Jiang responses.",
    )
    c05.add_argument("--processed-dir", type=Path, default=Path("data/processed/c04"))
    c05.add_argument("--checkpoint-dir", type=Path, default=Path("checkpoints/c05"))
    c05.add_argument("--report-dir", type=Path, default=Path("reports"))
    c05.add_argument(
        "--gwps",
        type=Path,
        default=Path("data/raw/replogle/K562_gwps_raw_bulk_01.h5ad"),
    )
    c05.add_argument("--panel", type=Path, default=None)
    c05.add_argument("--step-out", type=Path, default=Path("reports/steps/C05.json"))
    c05.set_defaults(func=_cmd_train_c05)

    c06 = sub.add_parser(
        "decode-c06",
        help="Decode the frozen C05 checkpoint into raw counts. Does not refit W1 or submit.",
    )
    c06.add_argument(
        "--checkpoint",
        type=Path,
        default=Path("checkpoints/c05/w1_dev_whole_context.npz"),
    )
    c06.add_argument("--bundle", type=Path, default=None)
    c06.add_argument("--processed-dir", type=Path, default=Path("data/processed/c04"))
    c06.add_argument("--out-dir", type=Path, default=Path("predictions/c06"))
    c06.add_argument("--step-out", type=Path, default=Path("reports/steps/C06.json"))
    c06.add_argument("--seed", type=int, default=0)
    c06.add_argument("--max-contexts", type=int, default=None)
    c06.add_argument("--max-targets", type=int, default=None)
    c06.add_argument("--cells-per-target", type=int, default=None)
    c06.add_argument("--diagnostic-cells", type=int, default=None)
    c06.add_argument(
        "--allow-fixture",
        action="store_true",
        help="Permit a non-official bundle. This does not write the submission .vcc.",
    )
    c06.set_defaults(func=_cmd_decode_c06)

    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except VCCError as exc:
        print(exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
