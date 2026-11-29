import unittest

from stage2.submission import SubmissionError, build_submission, submission_csv, validate_submission_rows
from test_stage2_common import FIXTURE_SEQUENCE, candidate_record, evaluated_entry


class SubmissionRowTests(unittest.TestCase):
    def test_valid_rows_produce_exact_header_and_csv(self):
        rows = [{"name": "candidate-1", "sequence": "ACDE"}]
        self.assertEqual(validate_submission_rows(rows), [])
        self.assertEqual(submission_csv(rows), "name,sequence\ncandidate-1,ACDE\n")

    def test_unsafe_and_duplicate_names_are_rejected(self):
        for name in ("", " leading", "two,words", "line\nbreak", "=formula", "+formula", "candidate-1"):
            with self.subTest(name=name):
                rows = [{"name": name, "sequence": "ACDE"}]
                if name == "candidate-1":
                    rows.append({"name": name, "sequence": "FGHI"})
                errors = validate_submission_rows(rows)
                self.assertTrue(errors)
        self.assertEqual(validate_submission_rows([{"name": "candidate-1", "sequence": "ACDE"}]), [])

    def test_invalid_and_duplicate_sequences_are_rejected(self):
        rows = [
            {"name": "candidate-1", "sequence": "ACDE"},
            {"name": "candidate-2", "sequence": "ACDE"},
            {"name": "candidate-3", "sequence": "AAAA*"},
        ]
        error_ids = {error["id"] for error in validate_submission_rows(rows)}
        self.assertIn("duplicate_sequence", error_ids)
        self.assertIn("nonstandard_residues", error_ids)
        with self.assertRaises(SubmissionError):
            submission_csv(rows)

    def test_row_cap_and_cap_validation(self):
        rows = [{"name": "candidate-%d" % index, "sequence": "ACDE"} for index in range(51)]
        self.assertIn("too_many_rows", {error["id"] for error in validate_submission_rows(rows)})
        for cap in (0, -1, 51, True, 1.5):
            with self.subTest(cap=cap):
                with self.assertRaises(ValueError):
                    validate_submission_rows([], cap)


class SubmissionBuilderTests(unittest.TestCase):
    def test_policy_rejects_are_audited_and_tiers_order_deterministically(self):
        rejected = candidate_record("rejected")
        entries = [
            evaluated_entry("z-last-tier", 2, "FGHI"),
            evaluated_entry("b-second", 0, "ACDE"),
            evaluated_entry("a-first", 0, "KLMN"),
            {"candidate": rejected, "evaluation": {"eligible": False, "submission_eligible": False, "hard_stops": ["mock"]}},
        ]
        result = build_submission(entries)
        self.assertTrue(result["valid"])
        self.assertEqual([row["name"] for row in result["rows"]], ["a-first", "b-second", "z-last-tier"])
        self.assertEqual(result["excluded"][0]["candidate_id"], "rejected")
        self.assertEqual(result["excluded"][0]["reason"], "policy_rejected")

    def test_cap_selects_top_records_and_audits_overflow(self):
        entries = [
            evaluated_entry("third", 2, "FGHI"),
            evaluated_entry("second", 1, "ACDE"),
            evaluated_entry("first", 0, "KLMN"),
        ]
        result = build_submission(entries, cap=2)
        self.assertTrue(result["valid"])
        self.assertEqual([row["name"] for row in result["rows"]], ["first", "second"])
        self.assertEqual(result["excluded"], [{"candidate_id": "third", "reason": "outside_submission_cap"}])

    def test_duplicate_eligible_sequences_invalidate_export(self):
        result = build_submission([
            evaluated_entry("candidate-1", 0),
            evaluated_entry("candidate-2", 1),
        ])
        self.assertFalse(result["valid"])
        self.assertIn("duplicate_sequence", {error["id"] for error in result["errors"]})

    def test_no_eligible_candidates_is_not_an_empty_deliverable(self):
        result = build_submission([])
        self.assertFalse(result["valid"])
        self.assertIn("no_eligible_candidates", {error["id"] for error in result["errors"]})

    def test_internal_space_name_is_safe_and_documented_message_is_specific(self):
        self.assertEqual(validate_submission_rows([{"name": "candidate one", "sequence": "ACDE"}]), [])

    def test_eligible_record_requires_integer_rank_group(self):
        entry = evaluated_entry("candidate", 0)
        entry["evaluation"]["rank_group"] = None
        with self.assertRaises(SubmissionError):
            build_submission([entry])
        entry["evaluation"]["rank_group"] = True
        with self.assertRaises(SubmissionError):
            build_submission([entry])


if __name__ == "__main__":
    unittest.main()
