import argparse
import json
import sys

from stage1.structure.analysis import run_structure_analysis
from stage1.util import Stage1Error


def parser():
    result = argparse.ArgumentParser(prog="stage1.structure", description="Offline Stage 1 candidate-patch structure metrics")
    commands = result.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="Compute A5 contacts and reference-mapped patch metrics from verified cached inputs")
    run.add_argument("--root", required=True, help="Project root containing data/manifest.json")
    run.add_argument("--audit-dir", required=True, help="Existing target audit directory")
    run.add_argument("--output-dir", required=True, help="Directory for the four structure outputs")
    run.add_argument("--evaluation-target", help="Digest-recorded cleaned Gc mmCIF/PDB target or its JSON descriptor")
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if args.command != "run":
            raise Stage1Error(f"Unknown command: {args.command}")
        result = run_structure_analysis(args.root, args.audit_dir, args.output_dir, args.evaluation_target)
    except Stage1Error as error:
        print(f"stage1.structure: {error}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
