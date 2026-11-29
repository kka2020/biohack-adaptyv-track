import argparse
import json
import sys
from pathlib import Path

from stage1.evidence import run_evidence
from stage1.fetch import fetch_sources
from stage1.mmcif_audit import run_audit
from stage1.provider.preflight import run_provider_preflight
from stage1.report import generate_report
from stage1.util import Stage1Error


def parser():
    result = argparse.ArgumentParser(prog="stage1", description="Stage 1 reference and provider preflight")
    result.add_argument("--root", default=".", help="Project root containing config/ and data/")
    commands = result.add_subparsers(dest="command", required=True)

    fetch = commands.add_parser("fetch", help="Fetch immutable public source snapshots")
    fetch.add_argument("--source", action="append", help="Fetch only this source ID; repeatable")

    commands.add_parser("audit", help="Verify cached inputs and audit mmCIF records offline")
    for name, help_text in (
        ("evidence", "Map source-attributed evidence into the cached reference audit"),
        ("provider", "Run public-catalog and mocked provider preflight; never submits a live job"),
        ("report", "Generate the independent-status Stage 1 handoff"),
    ):
        command = commands.add_parser(name, help=help_text)
        command.add_argument("--audit-dir", help="Use this audit artifact directory instead of latest")

    run = commands.add_parser("run", help="Run audit, evidence, provider dry run, and report")
    run.add_argument("--fetch", action="store_true", help="Refresh public source snapshots before auditing")
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    root = Path(args.root)
    try:
        if args.command == "fetch":
            result = {"sources": fetch_sources(root, only=args.source)}
        elif args.command == "audit":
            audit, rows, output = run_audit(root)
            result = {"status": audit["status"], "residue_rows": len(rows), "path": str(output)}
        elif args.command == "evidence":
            evidence, output = run_evidence(root, args.audit_dir)
            result = {"status": evidence["status"], "site_review": evidence["site_review"]["status"], "path": str(output)}
        elif args.command == "provider":
            provider, output = run_provider_preflight(root, args.audit_dir)
            result = {
                "status": provider["status"],
                "live_job_submitted": provider["live_job_submitted"],
                "path": str(output),
            }
        elif args.command == "report":
            _, output = generate_report(root, args.audit_dir)
            result = {"path": str(output)}
        elif args.command == "run":
            if args.fetch:
                fetch_sources(root)
            audit, rows, output = run_audit(root)
            evidence, _ = run_evidence(root, output)
            provider, _ = run_provider_preflight(root, output)
            _, report_path = generate_report(root, output)
            result = {
                "reference_audit": audit["status"],
                "site_review": evidence["site_review"]["status"],
                "provider_preflight": provider["status"],
                "residue_rows": len(rows),
                "live_job_submitted": provider["live_job_submitted"],
                "path": str(report_path),
            }
        else:
            raise Stage1Error(f"Unknown command: {args.command}")
    except Stage1Error as error:
        print(f"stage1: {error}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
