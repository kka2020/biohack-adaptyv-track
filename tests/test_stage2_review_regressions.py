import copy
import hashlib
import unittest

from stage2.candidates import attach_sequence_preflight
from stage2.evaluation_policy import evaluate_candidate, load_policy
from stage2.sequence import sequence_preflight
from stage2.submission import build_submission
from test_stage2_common import POLICY, ROOT, candidate_record, evaluated_entry


ORIGINAL_POLICY_PATH = ROOT / "config" / "stage2_evaluation_policy_hackathon.json"


class IndependentReviewRegressionTests(unittest.TestCase):
    def test_v2_preserves_original_and_declares_implemented_ordering(self):
        original = load_policy(ORIGINAL_POLICY_PATH)
        self.assertEqual(POLICY["supersedes"]["policy_id"], original["policy_id"])
        self.assertEqual(POLICY["supersedes"]["path"], "config/stage2_evaluation_policy_hackathon.json")
        self.assertEqual(POLICY["supersedes"]["sha256"], hashlib.sha256(ORIGINAL_POLICY_PATH.read_bytes()).hexdigest())
        self.assertEqual(original["status"], "frozen")
        self.assertEqual(original["ranking"]["rule"], "Sort by tier first, then apply the declared candidate metrics within each tier. Missing metrics remain null and are never treated as zero or favourable values. Weak scores affect ordering and caveats, not basic eligibility.")
        self.assertFalse(POLICY["ranking"]["metric_ordering_declared"])
        self.assertEqual(POLICY["ranking"]["ordering"], "rank_group_then_candidate_id")
        self.assertEqual(build_submission([evaluated_entry("fixture", 0)])["ordering"], POLICY["ranking"]["ordering"])

    def test_unknown_or_missing_check_state_is_explicitly_caveated(self):
        record = candidate_record(evaluations={
            "complex_prediction": {"evidence_status": "real_observed"},
            "binder_alone": {"evidence_status": "real_observed", "state": "pending"},
        })
        result = evaluate_candidate(record, POLICY)
        self.assertEqual(result["tier"], "C_generated_unscreened")
        self.assertIn("complex_prediction", result["caveat_ledger"]["missing_checks"])
        self.assertIn("binder_alone", result["caveat_ledger"]["missing_checks"])
        self.assertTrue(any("complex_prediction" in item and "binder_alone" in item for item in result["caveat_ledger"]["unknowns"]))

    def test_malformed_evaluation_collections_raise_clean_errors(self):
        for field in ("evaluations", "metrics"):
            for value in (None, "garbage", []):
                with self.subTest(field=field, value=value):
                    record = candidate_record()
                    record[field] = value
                    with self.assertRaises(ValueError):
                        evaluate_candidate(record, POLICY)

    def test_non_list_unknowns_and_caveats_raise_clean_errors(self):
        for field in ("unknowns", "caveats"):
            for value in (None, "not-a-list"):
                with self.subTest(field=field, value=value):
                    record = candidate_record()
                    record[field] = value
                    with self.assertRaises(ValueError):
                        evaluate_candidate(record, POLICY)

    def test_preflight_malformed_collections_raise_value_error_not_attribute_error(self):
        for field in ("evaluations", "metrics", "caveats"):
            with self.subTest(field=field):
                record = candidate_record()
                record[field] = None
                with self.assertRaises(ValueError):
                    attach_sequence_preflight(record, sequence_preflight(record["sequence"]))

    def test_required_for_tier_a_is_read_from_policy(self):
        policy = copy.deepcopy(POLICY)
        policy["evaluation_checks"]["complex_prediction"]["required_for_tier_a"] = False
        policy["evaluation_checks"]["second_model"]["required_for_tier_a"] = True
        record = candidate_record(evaluations={
            "intended_epitope_check": {"evidence_status": "computed_provisional", "state": "completed"},
        })
        self.assertEqual(evaluate_candidate(record, policy)["tier"], "B_partially_evaluated")
        record["evaluations"]["second_model"] = {"evidence_status": "real_observed", "state": "completed"}
        self.assertEqual(evaluate_candidate(record, policy)["tier"], "A_evaluated")

    def test_any_non_supporting_evaluation_label_is_preserved(self):
        record = candidate_record(evaluations={
            "complex_prediction": {"evidence_status": "real_observed", "state": "completed"},
            "binder_alone": {"evidence_status": "fabricated", "state": "completed"},
        })
        result = evaluate_candidate(record, POLICY)
        self.assertEqual(result["tier"], "B_partially_evaluated")
        self.assertTrue(any("fabricated" in item for item in result["caveat_ledger"]["interpretation_limitations"]))

    def test_metrics_are_returned_as_a_copy(self):
        record = candidate_record(metrics={"fixture": 1})
        result = evaluate_candidate(record, POLICY)
        result["metrics"]["fixture"] = 2
        self.assertEqual(record["metrics"]["fixture"], 1)

    def test_exact_cap_and_overflow_boundaries(self):
        def entries(count):
            return [evaluated_entry("candidate-%02d" % index, 0, "A" * (index + 1) + "C") for index in range(count)]
        fifty = build_submission(entries(50))
        self.assertTrue(fifty["valid"])
        self.assertEqual(len(fifty["rows"]), 50)
        self.assertEqual(fifty["excluded"], [])
        fifty_one = build_submission(entries(51))
        self.assertTrue(fifty_one["valid"])
        self.assertEqual(len(fifty_one["rows"]), 50)
        self.assertEqual(fifty_one["excluded"], [{"candidate_id": "candidate-50", "reason": "outside_submission_cap"}])


if __name__ == "__main__":
    unittest.main()
