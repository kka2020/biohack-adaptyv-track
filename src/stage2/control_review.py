import argparse
import json
import sys
from pathlib import Path

from stage1.util import sha256_file, utc_now, write_json
from stage2.control_results import adapt_control_results, apply_control_matrix
from stage2.source_documents import RealIntegrationError, SourceDocuments


def run_control_review(root, run_dir, output_dir, matrix_path, candidate_evaluation_path=None):
    root = Path(root)
    output_dir = Path(output_dir)
    source_run = (root / run_dir).resolve()
    if output_dir.resolve() == source_run or source_run in output_dir.resolve().parents:
        raise RealIntegrationError("Output directory must be outside the read-only source directory")
    source = SourceDocuments(root)
    matrix = source.load(matrix_path)
    if candidate_evaluation_path is not None:
        source.register_file(candidate_evaluation_path)
    controls = adapt_control_results(source, run_dir)
    result = apply_control_matrix(matrix, controls)
    result["matrix_sha256"] = source.digests[Path(matrix_path).as_posix()]
    result["source_digests"] = dict(sorted(source.digests.items()))
    source.assert_unchanged()
    output_dir.mkdir(parents=True, exist_ok=True)
    results_path = output_dir / "control_results.json"
    summary_path = output_dir / "control_review_summary.json"
    write_json(results_path, result)
    summary = {
        "schema_version": 1,
        "status": result["status"],
        "created_utc": utc_now(),
        "control_results_path": str(results_path),
        "control_results_sha256": sha256_file(results_path),
        "matrix_path": str(matrix_path),
        "matrix_sha256": result["matrix_sha256"],
        "candidate_submission_recommended": result["candidate_submission_recommended"],
        "candidate_tiers_changed": False,
        "candidate_evaluation_unchanged": candidate_evaluation_path is not None,
        "new_provider_jobs_requested": False,
        "source_unchanged": True,
    }
    write_json(summary_path, summary)
    return summary


def parser():
    result = argparse.ArgumentParser(prog="stage2.control_review", description="Apply the predeclared control matrix to static real control outputs")
    result.add_argument("--root", default=".")
    result.add_argument("--run-dir", required=True)
    result.add_argument("--output-dir", required=True)
    result.add_argument("--matrix", required=True)
    result.add_argument("--candidate-evaluation")
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        summary = run_control_review(args.root, args.run_dir, args.output_dir, args.matrix, args.candidate_evaluation)
    except (RealIntegrationError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage2.control_review: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
