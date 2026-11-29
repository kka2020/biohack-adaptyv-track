import argparse
import json
import sys
from collections import Counter
from pathlib import Path

from stage1.util import atomic_write, read_json, sha256_file, write_json
from stage2.candidates import attach_sequence_preflight
from stage2.evaluation_policy import evaluate_candidate, load_policy
from stage2.sequence import sequence_preflight
from stage2.submission import SubmissionError, build_submission, submission_csv


class Stage2Error(RuntimeError):
    pass


def _path_key(path):
    return str(Path(path).resolve()).casefold()


def _distinct_paths(inputs, outputs):
    input_paths = {_path_key(path) for path in inputs}
    output_paths = [_path_key(path) for path in outputs]
    if len(set(output_paths)) != len(output_paths) or input_paths.intersection(output_paths):
        raise Stage2Error("Input and output paths must be distinct, including case-insensitive collisions")


def run_evaluation(
    policy_path,
    candidates_path,
    output_path,
    preflight=False,
    submission_csv_path=None,
    submission_audit_path=None,
):
    if bool(submission_csv_path) != bool(submission_audit_path):
        raise Stage2Error("Submission CSV and audit paths must be supplied together")
    outputs = [output_path]
    if submission_csv_path:
        outputs.extend([submission_csv_path, submission_audit_path])
    _distinct_paths([policy_path, candidates_path], outputs)
    policy = load_policy(policy_path)
    if policy.get("status") != "frozen":
        raise Stage2Error("Evaluation policy must be frozen")
    records = read_json(candidates_path)
    if not isinstance(records, list):
        raise Stage2Error("Candidate input must be a JSON list")

    entries = []
    candidate_ids = set()
    for record in records:
        if not isinstance(record, dict):
            raise Stage2Error("Every candidate record must be a JSON object")
        candidate_id = record.get("candidate_id")
        if isinstance(candidate_id, str) and candidate_id:
            if candidate_id in candidate_ids:
                raise Stage2Error("Duplicate candidate_id: " + candidate_id)
            candidate_ids.add(candidate_id)
        if preflight:
            record = attach_sequence_preflight(record, sequence_preflight(record.get("sequence")))
        entries.append({"candidate": record, "evaluation": evaluate_candidate(record, policy)})
    submission = build_submission(entries) if submission_csv_path else None
    if submission is not None and not submission["valid"]:
        raise SubmissionError("Submission validation failed: " + "; ".join(error["message"] for error in submission["errors"]))

    policy_digest = sha256_file(policy_path)
    results = [entry["evaluation"] for entry in entries]
    write_json(output_path, {
        "schema_version": 1,
        "policy_id": policy["policy_id"],
        "policy_sha256": policy_digest,
        "candidate_count": len(results),
        "tier_counts": dict(sorted(Counter(result["tier"] for result in results).items())),
        "evidence_claim": policy["scope"]["candidate_claim"],
        "results": results,
    })
    summary = {
        "candidate_count": len(results),
        "tier_counts": dict(sorted(Counter(result["tier"] for result in results).items())),
        "output": str(output_path),
    }
    if submission is not None:
        atomic_write(submission_csv_path, submission_csv(submission["rows"]))
        write_json(submission_audit_path, {
            "schema_version": 1,
            "policy_id": policy["policy_id"],
            "policy_sha256": policy_digest,
            "evaluation_output": str(output_path),
            **submission,
        })
        summary.update({
            "submission_csv": str(submission_csv_path),
            "submission_audit": str(submission_audit_path),
            "submission_rows": len(submission["rows"]),
        })
    return summary


def parser():
    result = argparse.ArgumentParser(prog="stage2", description="Offline Stage 2 candidate evaluation and submission tooling")
    commands = result.add_subparsers(dest="command", required=True)
    evaluate = commands.add_parser("evaluate", help="Evaluate candidate JSON records without provider or network access")
    evaluate.add_argument("--policy", required=True)
    evaluate.add_argument("--candidates", required=True, help="JSON list of candidate records")
    evaluate.add_argument("--output", required=True)
    evaluate.add_argument("--preflight", action="store_true", help="Attach local sequence-only checks before evaluation")
    evaluate.add_argument("--submission-csv")
    evaluate.add_argument("--submission-audit")
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        result = run_evaluation(
            args.policy,
            args.candidates,
            args.output,
            preflight=args.preflight,
            submission_csv_path=args.submission_csv,
            submission_audit_path=args.submission_audit,
        )
    except (Stage2Error, SubmissionError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage2: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
