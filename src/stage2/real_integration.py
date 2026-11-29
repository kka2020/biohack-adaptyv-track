import argparse
import json
import sys
from pathlib import Path

from stage1.util import sha256_file, utc_now, write_json
from stage2.candidates import attach_sequence_preflight
from stage2.cli import run_evaluation
from stage2.control_matrix import build_control_matrix
from stage2.evaluation_policy import evaluate_candidate, load_policy
from stage2.real_records import adapt_candidate_records
from stage2.source_documents import RealIntegrationError, SourceDocuments
from stage2.sequence import sequence_preflight


def run_real_integration(root, run_dir, output_dir, policy_path, target_config_path):
    root = Path(root)
    output_dir = Path(output_dir)
    source_run = (root / run_dir).resolve()
    if output_dir.resolve() == source_run or source_run in output_dir.resolve().parents:
        raise RealIntegrationError("Output directory must be outside the read-only source directory")
    policy = load_policy(policy_path)
    if policy.get("status") != "frozen":
        raise RealIntegrationError("Evaluation policy must be frozen")
    source = SourceDocuments(root)
    records, metadata = adapt_candidate_records(source, run_dir, target_config_path, policy)
    a5_draft = source.load(Path(run_dir) / "a5_control_request_draft.json")
    decoy_draft = source.load(Path(run_dir) / "decoy_001_request_draft.json")
    monomer_draft = source.load(Path(run_dir) / "monomer_001_request_draft.json")
    matrix = build_control_matrix(a5_draft, decoy_draft, monomer_draft, utc_now())
    for record in records:
        evaluated = attach_sequence_preflight(record, sequence_preflight(record["sequence"]))
        evaluate_candidate(evaluated, policy)

    output_dir.mkdir(parents=True, exist_ok=True)
    records_path = output_dir / "candidate_records.json"
    matrix_path = output_dir / "control_interpretation_matrix.json"
    evaluation_path = output_dir / "evaluation.json"
    summary_path = output_dir / "integration_summary.json"
    write_json(records_path, records)
    write_json(matrix_path, matrix)
    evaluation = run_evaluation(policy_path, records_path, evaluation_path, preflight=True)
    source.assert_unchanged()
    metadata["source_digests"] = dict(sorted(source.digests.items()))
    summary = {
        "schema_version": 1,
        "status": "evaluation_complete_no_submission_csv",
        "created_utc": utc_now(),
        "policy_path": str(policy_path),
        "policy_sha256": sha256_file(policy_path),
        "source": metadata,
        "source_unchanged": True,
        "source_promotion_decision_preserved": True,
        "control_results_used": False,
        "submission_csv_created": False,
        "evaluation": evaluation,
        "outputs": {
            "candidate_records": {"path": str(records_path), "sha256": sha256_file(records_path)},
            "control_matrix": {"path": str(matrix_path), "sha256": sha256_file(matrix_path)},
            "evaluation": {"path": str(evaluation_path), "sha256": sha256_file(evaluation_path)},
        },
    }
    write_json(summary_path, summary)
    return summary


def parser():
    result = argparse.ArgumentParser(prog="stage2.real_integration", description="Adapt static real Stage 2 records and evaluate them offline only")
    result.add_argument("--root", default=".")
    result.add_argument("--run-dir", required=True)
    result.add_argument("--output-dir", required=True)
    result.add_argument("--policy", required=True)
    result.add_argument("--target-config", required=True)
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        summary = run_real_integration(args.root, args.run_dir, args.output_dir, args.policy, args.target_config)
    except (RealIntegrationError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage2.real_integration: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
