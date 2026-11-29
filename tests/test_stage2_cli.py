import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from stage1.util import read_json, sha256_file, write_json
from stage2.cli import main, run_evaluation
from test_stage2_common import POLICY, POLICY_PATH, candidate_record


class Stage2CliTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.candidates = self.root / "candidates.json"
        self.output = self.root / "evaluation.json"
        self.csv = self.root / "ranked.csv"
        self.audit = self.root / "submission_audit.json"

    def tearDown(self):
        self.temporary.cleanup()

    def write_candidates(self, records):
        write_json(self.candidates, records)

    def arguments(self):
        return [
            "evaluate",
            "--policy", str(POLICY_PATH),
            "--candidates", str(self.candidates),
            "--output", str(self.output),
            "--preflight",
            "--submission-csv", str(self.csv),
            "--submission-audit", str(self.audit),
        ]

    def test_offline_cli_evaluates_preflights_and_exports_audited_csv(self):
        self.write_candidates([candidate_record("fixture-candidate")])
        stdout = io.StringIO()
        with redirect_stdout(stdout):
            status = main(self.arguments())
        self.assertEqual(status, 0)
        summary = json.loads(stdout.getvalue())
        self.assertEqual(summary["submission_rows"], 1)
        self.assertEqual(summary["tier_counts"], {"B_partially_evaluated": 1})
        self.assertEqual(self.csv.read_text().splitlines()[0], "name,sequence")
        evaluation = read_json(self.output)
        self.assertEqual(evaluation["policy_sha256"], sha256_file(POLICY_PATH))
        self.assertEqual(evaluation["results"][0]["metrics"]["sequence_length"], 70)
        audit = read_json(self.audit)
        self.assertTrue(audit["valid"])
        self.assertEqual(audit["included"][0]["candidate_id"], "fixture-candidate")
        self.assertIn("not measured binding", evaluation["evidence_claim"])

    def test_run_evaluation_is_deterministic(self):
        self.write_candidates([candidate_record("fixture-candidate")])
        first = run_evaluation(POLICY_PATH, self.candidates, self.output, preflight=True, submission_csv_path=self.csv, submission_audit_path=self.audit)
        evaluation_bytes = self.output.read_bytes()
        csv_bytes = self.csv.read_bytes()
        audit_bytes = self.audit.read_bytes()
        second = run_evaluation(POLICY_PATH, self.candidates, self.output, preflight=True, submission_csv_path=self.csv, submission_audit_path=self.audit)
        self.assertEqual(first, second)
        self.assertEqual(self.output.read_bytes(), evaluation_bytes)
        self.assertEqual(self.csv.read_bytes(), csv_bytes)
        self.assertEqual(self.audit.read_bytes(), audit_bytes)

    def test_rejected_candidates_do_not_create_empty_submission(self):
        record = candidate_record(evidence_status="mock")
        self.write_candidates([record])
        stderr = io.StringIO()
        with redirect_stderr(stderr):
            status = main(self.arguments())
        self.assertEqual(status, 1)
        self.assertIn("No eligible candidates", stderr.getvalue())
        self.assertFalse(self.output.exists())
        self.assertFalse(self.csv.exists())
        self.assertFalse(self.audit.exists())

    def test_duplicate_sequences_fail_before_any_output_is_written(self):
        self.write_candidates([candidate_record("one"), candidate_record("two")])
        with redirect_stderr(io.StringIO()):
            status = main(self.arguments())
        self.assertEqual(status, 1)
        self.assertFalse(self.output.exists())
        self.assertFalse(self.csv.exists())
        self.assertFalse(self.audit.exists())

    def test_draft_policy_is_rejected(self):
        draft = self.root / "draft.json"
        document = dict(POLICY)
        document["status"] = "draft"
        write_json(draft, document)
        self.write_candidates([candidate_record()])
        with redirect_stderr(io.StringIO()):
            status = main([
                "evaluate", "--policy", str(draft), "--candidates", str(self.candidates), "--output", str(self.output),
            ])
        self.assertEqual(status, 1)
        self.assertFalse(self.output.exists())

    def test_input_output_collision_is_rejected_without_overwrite(self):
        self.write_candidates([candidate_record()])
        original = self.candidates.read_bytes()
        with redirect_stderr(io.StringIO()):
            status = main([
                "evaluate", "--policy", str(POLICY_PATH), "--candidates", str(self.candidates), "--output", str(self.candidates),
            ])
        self.assertEqual(status, 1)
        self.assertEqual(self.candidates.read_bytes(), original)

    def test_submission_arguments_must_be_paired(self):
        self.write_candidates([candidate_record()])
        with redirect_stderr(io.StringIO()):
            status = main([
                "evaluate", "--policy", str(POLICY_PATH), "--candidates", str(self.candidates),
                "--output", str(self.output), "--submission-csv", str(self.csv),
            ])
        self.assertEqual(status, 1)
        self.assertFalse(self.output.exists())

    def test_preflight_does_not_overwrite_existing_evaluation(self):
        record = candidate_record(evaluations={"developability": {"evidence_status": "real_observed", "state": "completed"}})
        self.write_candidates([record])
        with redirect_stderr(io.StringIO()):
            status = main(self.arguments())
        self.assertEqual(status, 1)
        self.assertFalse(self.output.exists())

    def test_duplicate_candidate_id_fails_even_without_submission(self):
        self.write_candidates([candidate_record("duplicate"), candidate_record("duplicate")])
        stderr = io.StringIO()
        with redirect_stderr(stderr):
            status = main([
                "evaluate", "--policy", str(POLICY_PATH), "--candidates", str(self.candidates), "--output", str(self.output),
            ])
        self.assertEqual(status, 1)
        self.assertIn("Duplicate candidate_id", stderr.getvalue())
        self.assertFalse(self.output.exists())

    def test_case_insensitive_output_collision_is_rejected(self):
        self.write_candidates([candidate_record()])
        with redirect_stderr(io.StringIO()):
            status = main([
                "evaluate", "--policy", str(POLICY_PATH), "--candidates", str(self.candidates),
                "--output", str(self.output), "--submission-csv", str(self.root / "EVALUATION.JSON"),
                "--submission-audit", str(self.audit),
            ])
        self.assertEqual(status, 1)
        self.assertFalse(self.output.exists())

    def test_malformed_preflight_collections_return_clean_error(self):
        record = candidate_record()
        record["metrics"] = None
        self.write_candidates([record])
        stderr = io.StringIO()
        with redirect_stderr(stderr):
            status = main(self.arguments())
        self.assertEqual(status, 1)
        self.assertIn("metrics must be an object", stderr.getvalue())
        self.assertNotIn("Traceback", stderr.getvalue())
        self.assertFalse(self.output.exists())

    def test_candidate_input_must_be_a_list(self):
        write_json(self.candidates, candidate_record())
        with redirect_stderr(io.StringIO()):
            status = main([
                "evaluate", "--policy", str(POLICY_PATH), "--candidates", str(self.candidates), "--output", str(self.output),
            ])
        self.assertEqual(status, 1)
        self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main()
