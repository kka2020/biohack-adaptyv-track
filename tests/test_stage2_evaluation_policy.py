import copy
import hashlib
import unittest
from pathlib import Path

from stage2.evaluation_policy import evaluate_candidate, load_policy


ROOT = Path(__file__).resolve().parents[1]
POLICY_PATH = ROOT / "config" / "stage2_evaluation_policy_hackathon.json"
POLICY = load_policy(POLICY_PATH)


def file_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evaluation(evidence_status="real_observed", state="completed"):
    return {"evidence_status": evidence_status, "state": state}


def candidate_fixture():
    target = copy.deepcopy(POLICY["scope"]["target"])
    target["hotspots_present_with_observed_coordinates"] = True
    return {
        "candidate_id": "policy-fixture-only",
        "evidence_status": "real_observed",
        "sequence": "A" * 70,
        "target": target,
        "provenance": {
            "run_id": "policy-fixture-run",
            "source_path": "tests/fixtures/policy-only",
            "input_sha256": "1" * 64,
            "output_sha256": "2" * 64,
        },
        "provider": {
            "used": True,
            "job_authorized": True,
            "within_spend_cap": True,
            "job_name": "policy-fixture-job",
        },
        "work_completed": "Synthetic policy fixture for a real-output candidate record; not a scientific result.",
        "evaluations": {
            "complex_prediction": evaluation(),
            "binder_alone": evaluation("computed_provisional"),
        },
        "unknowns": ["The assay conformation is unknown."],
        "caveats": ["The target site is provisional."],
        "metrics": {"ipSAE_min": None, "fixture_score": 0.0},
    }


class Stage2EvaluationPolicyTests(unittest.TestCase):
    def setUp(self):
        self.candidate = candidate_fixture()

    def evaluate(self):
        return evaluate_candidate(self.candidate, POLICY)

    def test_policy_is_a_digest_bound_successor_with_no_scientific_hard_stops(self):
        self.assertEqual(POLICY["status"], "frozen")
        self.assertEqual(POLICY["origin"]["pre_registered_before_gc_canary_metrics_review"], True)
        supersedes = POLICY["supersedes"]
        self.assertEqual(supersedes["sha256"], file_digest(ROOT / supersedes["path"]))
        preserved = supersedes["preserved_stage1_policy"]
        self.assertEqual(preserved["sha256"], file_digest(ROOT / preserved["path"]))
        stop_ids = {stop["id"] for stop in POLICY["hard_stops"]}
        self.assertEqual(stop_ids, {
            "non_real_candidate_evidence",
            "untraceable_provenance",
            "wrong_target_identity",
            "hotspots_missing_coordinates",
            "ineligible_sequence",
            "unapproved_provider_spend",
        })
        self.assertTrue(POLICY["ranking"]["partial_or_weak_candidates_allowed"])
        self.assertTrue(POLICY["ranking"]["unscreened_fallback_allowed"])

    def test_evaluated_candidate_is_tier_a_and_has_a_complete_ledger(self):
        result = self.evaluate()
        self.assertTrue(result["eligible"])
        self.assertEqual(result["tier"], "A_evaluated")
        self.assertEqual(result["rank_group"], 0)
        ledger = result["caveat_ledger"]
        self.assertEqual(set(ledger), set(POLICY["caveat_ledger"]["required_fields"]))
        self.assertEqual(ledger["source_input_digest"], "1" * 64)
        self.assertEqual(ledger["source_output_digest"], "2" * 64)
        self.assertEqual(ledger["evidence_type"], "real_observed")
        self.assertIn("Experimental binding, affinity, and viral neutralisation remain unobserved.", ledger["unknowns"])

    def test_weak_real_results_remain_evaluated_and_are_caveated(self):
        self.candidate["evaluations"] = {
            "complex_prediction": evaluation(state="weak"),
            "intended_epitope_check": evaluation("computed_provisional", "weak"),
        }
        result = self.evaluate()
        self.assertTrue(result["eligible"])
        self.assertEqual(result["tier"], "A_evaluated")
        self.assertEqual(result["caveat_ledger"]["weak_checks"], ["complex_prediction", "intended_epitope_check"])

    def test_one_real_screen_is_partial_not_rejected(self):
        self.candidate["evaluations"] = {"complex_prediction": evaluation()}
        result = self.evaluate()
        self.assertTrue(result["eligible"])
        self.assertEqual(result["tier"], "B_partially_evaluated")
        self.assertIn("binder_alone", result["caveat_ledger"]["missing_checks"])
        self.assertIn("multi_seed", result["caveat_ledger"]["missing_checks"])

    def test_real_unscreened_sequence_is_an_explicit_fallback(self):
        self.candidate["evaluations"] = {}
        result = self.evaluate()
        self.assertTrue(result["submission_eligible"])
        self.assertEqual(result["tier"], "C_generated_unscreened")
        self.assertIn("complex_prediction", result["caveat_ledger"]["missing_checks"])
        self.assertTrue(any("unscreened fallback" in item for item in result["caveat_ledger"]["interpretation_limitations"]))

    def test_failed_screen_is_preserved_without_becoming_validation(self):
        self.candidate["evaluations"] = {"complex_prediction": evaluation(state="failed")}
        result = self.evaluate()
        self.assertTrue(result["eligible"])
        self.assertEqual(result["tier"], "C_generated_unscreened")
        self.assertEqual(result["caveat_ledger"]["failed_checks"], ["complex_prediction"])

    def test_mock_dry_run_and_unresolved_candidates_are_rejected(self):
        for status in ("mock", "dry_run", "unresolved"):
            with self.subTest(status=status):
                self.candidate["evidence_status"] = status
                result = self.evaluate()
                self.assertFalse(result["eligible"])
                self.assertIn("non_real_candidate_evidence", result["hard_stops"])

    def test_mock_check_is_not_counted_as_candidate_validation(self):
        self.candidate["evaluations"] = {
            "complex_prediction": evaluation(),
            "binder_alone": evaluation("mock"),
        }
        result = self.evaluate()
        self.assertEqual(result["tier"], "B_partially_evaluated")
        self.assertTrue(any("mock" in item for item in result["caveat_ledger"]["interpretation_limitations"]))

    def test_missing_or_invalid_provenance_is_rejected(self):
        mutations = {
            "candidate_id": "",
            "work_completed": "",
            "input_sha256": "not-a-digest",
            "output_sha256": None,
            "source_path": "",
            "run_id": None,
        }
        for field, value in mutations.items():
            with self.subTest(field=field):
                candidate = candidate_fixture()
                if field in candidate["provenance"]:
                    candidate["provenance"][field] = value
                else:
                    candidate[field] = value
                result = evaluate_candidate(candidate, POLICY)
                self.assertIn("untraceable_provenance", result["hard_stops"])

    def test_wrong_target_identity_and_hotspot_coordinates_are_rejected(self):
        mutations = {
            "sha256": "0" * 64,
            "chain": "B",
            "hotspots": [234, 235, 999],
        }
        for field, value in mutations.items():
            with self.subTest(field=field):
                self.candidate["target"][field] = value
                self.assertIn("wrong_target_identity", self.evaluate()["hard_stops"])
        self.candidate = candidate_fixture()
        self.candidate["target"]["hotspots_present_with_observed_coordinates"] = False
        self.assertIn("hotspots_missing_coordinates", self.evaluate()["hard_stops"])

    def test_ineligible_sequences_are_rejected_but_maximum_length_is_allowed(self):
        for sequence in ("", "A" * 251, "AAAA*", "AAAA/BBBB", "aaaa", "AAAA\n"):
            with self.subTest(sequence=sequence[:20], length=len(sequence)):
                self.candidate["sequence"] = sequence
                self.assertIn("ineligible_sequence", self.evaluate()["hard_stops"])
        self.candidate["sequence"] = "A" * 250
        self.assertTrue(self.evaluate()["eligible"])

    def test_unapproved_or_over_cap_provider_use_is_rejected(self):
        for field in ("job_authorized", "within_spend_cap"):
            with self.subTest(field=field):
                self.candidate["provider"][field] = False
                self.assertIn("unapproved_provider_spend", self.evaluate()["hard_stops"])
        self.candidate = candidate_fixture()
        self.candidate["provider"]["job_name"] = ""
        self.assertIn("unapproved_provider_spend", self.evaluate()["hard_stops"])

    def test_missing_metrics_remain_null_and_zero_is_not_changed(self):
        result = self.evaluate()
        self.assertIsNone(result["metrics"]["ipSAE_min"])
        self.assertEqual(result["metrics"]["fixture_score"], 0.0)


if __name__ == "__main__":
    unittest.main()
