import copy
import unittest
from pathlib import Path

from stage1.util import read_json, sha256_file
from stage3.result_evaluation import evaluate_candidate, evaluate_candidates, rank_evaluations, select_for_export


ROOT = Path(__file__).resolve().parents[1]
POLICY_PATH = ROOT / "config" / "stage3_pilot_policy.json"
POLICY = read_json(POLICY_PATH)
SEQUENCE = "ACDEFGHIKLMNPQRSTVWY" * 3 + "ACDEFGHIKL"


def candidate_fixture(candidate_id="fixture-candidate"):
    site = POLICY["scope"]["sites"]["3D8"]
    return {
        "candidate_id": candidate_id,
        "evidence_status": "real_observed",
        "sequence": SEQUENCE,
        "target": {
            "sha256": POLICY["scope"]["target_sha256"],
            "chain": "A",
            "site_id": "3D8",
            "hotspots": list(site["hotspots"]),
            "hotspots_present_with_observed_coordinates": True,
        },
        "provenance": {
            "run_id": "fixture-only-run",
            "source_path": "tests/fixtures/stage3-result-evaluation",
            "input_sha256": "1" * 64,
            "output_sha256": "2" * 64,
        },
        "provider": {
            "used": True,
            "job_authorized": True,
            "within_spend_cap": True,
            "job_name": "fixture-only-job",
        },
        "work_completed": "Synthetic fixture only; no real Gc candidate or binding result exists here.",
        "metrics": {
            "design_filters_pass": True,
            "design_ptm": 0.8,
            "filter_rmsd_angstrom": 2.0,
            "hotspots": [
                {"position": position, "nearest_distance_angstrom": 4.0, "is_purification_or_cloning_tag": False}
                for position in site["hotspots"]
            ],
            "target_core_ca_rmsd_angstrom": 1.0,
            "binder_fold": {"filter_rmsd_angstrom": 2.0},
            "developability": {"flags": ["advisory-only"]},
            "independent_interface": {
                "ipSAE_interface": 0.25,
                "intended_hotspot_pairs_with_symmetric_pae_at_most_10_angstrom": 1,
                "intended_epitope_geometry_rechecked": True,
            },
            "confirmation": {
                "second_model_or_second_seed": True,
                "intended_epitope_reproduced": True,
                "no_severe_clash": True,
            },
            "binder_target_pairs_below_2_angstrom": 0,
            "backbone_group": "fixture-scaffold",
            "liability_score": 0.1,
        },
        "unknowns": ["Fixture uncertainty"],
        "caveats": ["Fixture caveat"],
        "failed_checks": [],
    }


class ResultEvaluationTests(unittest.TestCase):
    def setUp(self):
        self.candidate = candidate_fixture()

    def evaluate(self):
        return evaluate_candidate(self.candidate, POLICY)

    def test_all_gates_pass_recommendation_without_export_authorization(self):
        result = self.evaluate()
        self.assertEqual(result["tier"], "submission_recommended")
        self.assertTrue(result["submission_recommended"])
        self.assertFalse(result["export_authorized"])
        self.assertEqual(result["intended_hotspot_direct_contacts"], 3)
        self.assertEqual(set(result["caveat_ledger"]), set(POLICY["caveat_ledger"]["required_fields"]))
        self.assertEqual(result["caveat_ledger"]["source_input_digest"], "1" * 64)
        self.assertEqual(result["caveat_ledger"]["source_output_digest"], "2" * 64)

    def test_missing_design_ptm_holds_and_remains_null(self):
        self.candidate["metrics"]["design_ptm"] = None
        result = self.evaluate()
        self.assertEqual(result["tier"], "hold_for_evidence")
        self.assertIn("design_ptm", result["missing_metrics"])
        self.assertIsNone(result["metrics"]["design_ptm"])

    def test_weak_design_metrics_fall_back(self):
        self.candidate["metrics"]["design_ptm"] = 0.7
        self.candidate["metrics"]["filter_rmsd_angstrom"] = 3.0
        result = self.evaluate()
        self.assertEqual(result["tier"], "unvalidated_fallback")
        self.assertIn("design_ptm", result["weak_checks"])
        self.assertIn("filter_rmsd", result["weak_checks"])

    def test_hotspot_distance_and_purification_tag_contact_rules(self):
        self.candidate["metrics"]["hotspots"][0]["nearest_distance_angstrom"] = 9.0
        result = self.evaluate()
        self.assertEqual(result["tier"], "unvalidated_fallback")
        self.assertIn("epitope_geometry:234", result["weak_checks"])
        self.candidate = candidate_fixture()
        for item in self.candidate["metrics"]["hotspots"][:2]:
            item["is_purification_or_cloning_tag"] = True
        result = self.evaluate()
        self.assertEqual(result["intended_hotspot_direct_contacts"], 1)
        self.assertIn("direct_hotspot_contacts", result["weak_checks"])

    def test_target_drift_and_binder_fold_gates(self):
        self.candidate["metrics"]["target_core_ca_rmsd_angstrom"] = 3.1
        self.assertIn("target_drift", self.evaluate()["weak_checks"])
        self.candidate = candidate_fixture()
        self.candidate["metrics"]["binder_fold"]["filter_rmsd_angstrom"] = 2.6
        self.assertIn("binder_fold", self.evaluate()["weak_checks"])

    def test_missing_fold_and_developability_hold(self):
        del self.candidate["metrics"]["binder_fold"]
        result = self.evaluate()
        self.assertEqual(result["tier"], "hold_for_evidence")
        self.assertIn("binder_fold", result["missing_metrics"])
        self.candidate = candidate_fixture()
        del self.candidate["metrics"]["developability"]
        result = self.evaluate()
        self.assertEqual(result["tier"], "hold_for_evidence")
        self.assertIn("developability", result["missing_metrics"])

    def test_recorded_liability_violations_block_recommendation(self):
        self.candidate["metrics"]["developability"] = {
            "liability_high_severity_violations": 12,
            "liability_num_violations": 27,
            "liability_score": 183,
        }
        result = self.evaluate()
        self.assertEqual(result["tier"], "unvalidated_fallback")
        self.assertFalse(result["submission_recommended"])
        self.assertIn("developability_liabilities", result["weak_checks"])
        self.candidate["metrics"]["developability"] = {
            "liability_high_severity_violations": 0,
            "liability_num_violations": 0,
            "liability_score": 0,
        }
        self.assertEqual(self.evaluate()["tier"], "submission_recommended")

    def test_explicit_protocol_liability_failure_blocks_recommendation(self):
        self.candidate["metrics"]["developability"]["protocol_liability_filters_pass"] = False
        result = self.evaluate()
        self.assertEqual(result["tier"], "unvalidated_fallback")
        self.assertIn("developability", result["weak_checks"])

    def test_independent_interface_missing_and_weak_cases(self):
        del self.candidate["metrics"]["independent_interface"]
        result = self.evaluate()
        self.assertEqual(result["tier"], "hold_for_evidence")
        self.assertIn("independent_interface", result["missing_metrics"])
        self.candidate = candidate_fixture()
        self.candidate["metrics"]["independent_interface"]["ipSAE_interface"] = 0.1
        self.assertIn("independent_ipSAE", self.evaluate()["weak_checks"])
        self.candidate = candidate_fixture()
        self.candidate["metrics"]["independent_interface"]["intended_hotspot_pairs_with_symmetric_pae_at_most_10_angstrom"] = 0
        self.assertIn("intended_hotspot_pae_pairs", self.evaluate()["weak_checks"])
        self.candidate = candidate_fixture()
        self.candidate["metrics"]["independent_interface"]["intended_epitope_geometry_rechecked"] = False
        self.assertIn("independent_epitope_recheck", self.evaluate()["weak_checks"])

    def test_confirmation_missing_and_failed_cases(self):
        del self.candidate["metrics"]["confirmation"]
        result = self.evaluate()
        self.assertEqual(result["tier"], "hold_for_evidence")
        self.assertIn("confirmation", result["missing_metrics"])
        self.candidate = candidate_fixture()
        self.candidate["metrics"]["confirmation"]["second_model_or_second_seed"] = False
        self.assertIn("second_model_or_second_seed", self.evaluate()["weak_checks"])
        self.candidate = candidate_fixture()
        self.candidate["metrics"]["confirmation"]["no_severe_clash"] = False
        self.assertIn("confirmation_no_severe_clash", self.evaluate()["weak_checks"])

    def test_severe_clash_is_rejected(self):
        self.candidate["metrics"]["binder_target_pairs_below_2_angstrom"] = 1
        result = self.evaluate()
        self.assertEqual(result["tier"], "rejected")
        self.assertIn("severe_clash", result["hard_stops"])

    def test_integrity_hard_stops(self):
        cases = []
        candidate = candidate_fixture()
        candidate["evidence_status"] = "mock"
        cases.append((candidate, "non_real_candidate_evidence"))
        candidate = candidate_fixture()
        candidate["target"]["sha256"] = "0" * 64
        cases.append((candidate, "wrong_target_identity"))
        candidate = candidate_fixture()
        candidate["target"]["hotspots_present_with_observed_coordinates"] = False
        cases.append((candidate, "hotspots_missing_coordinates"))
        candidate = candidate_fixture()
        candidate["sequence"] = "AAAA*"
        cases.append((candidate, "ineligible_sequence"))
        candidate = candidate_fixture()
        candidate["provider"]["job_authorized"] = False
        cases.append((candidate, "unapproved_provider_spend"))
        candidate = candidate_fixture()
        candidate["provenance"]["input_sha256"] = "invalid"
        cases.append((candidate, "untraceable_provenance"))
        for candidate, stop in cases:
            with self.subTest(stop=stop):
                self.assertIn(stop, evaluate_candidate(candidate, POLICY)["hard_stops"])

    def test_duplicate_candidates_and_sequences_are_rejected(self):
        results = evaluate_candidates([candidate_fixture("one"), candidate_fixture("two")], POLICY)
        self.assertEqual(results[1]["tier"], "rejected")
        self.assertIn("duplicate_sequence", results[1]["hard_stops"])
        results = evaluate_candidates([candidate_fixture("same"), candidate_fixture("same")], POLICY)
        self.assertEqual(results[1]["tier"], "rejected")
        self.assertIn("duplicate_candidate", results[1]["hard_stops"])

    def test_null_metrics_sort_last(self):
        first = evaluate_candidate(candidate_fixture("with-score"), POLICY)
        second_candidate = candidate_fixture("without-score")
        second_candidate["metrics"]["independent_interface"]["ipSAE_interface"] = None
        second = evaluate_candidate(second_candidate, POLICY)
        ranked = rank_evaluations([second, first], POLICY)
        self.assertEqual(ranked[0]["candidate_id"], "with-score")

    def test_export_selection_enforces_backbone_and_submission_caps_without_authorization(self):
        results = [evaluate_candidate(candidate_fixture("candidate-%d" % index), POLICY) for index in range(7)]
        selection = select_for_export(results, POLICY)
        self.assertEqual(len(selection["candidates"]), 2)
        self.assertEqual(selection["excluded"][-1]["reason"], "backbone_group_cap")
        self.assertFalse(selection["export_authorized"])
        self.assertTrue(selection["explicit_export_decision_required"])
        for index, result in enumerate(results):
            result["metrics"]["backbone_group"] = "scaffold-%d" % index
        selection = select_for_export(results, POLICY)
        self.assertEqual(len(selection["candidates"]), 5)
        self.assertEqual(selection["excluded"][-1]["reason"], "submission_cap")

    def test_negative_geometry_is_rejected_as_malformed(self):
        self.candidate["metrics"]["hotspots"][0]["nearest_distance_angstrom"] = -1.0
        with self.assertRaises(ValueError):
            self.evaluate()
        self.candidate = candidate_fixture()
        self.candidate["metrics"]["binder_target_pairs_below_2_angstrom"] = -1
        with self.assertRaises(ValueError):
            self.evaluate()

    def test_unhashable_sequence_returns_eligibility_rejection(self):
        self.candidate["sequence"] = ["ACDE"]
        result = evaluate_candidates([self.candidate], POLICY)[0]
        self.assertEqual(result["tier"], "rejected")
        self.assertIn("ineligible_sequence", result["hard_stops"])

    def test_malformed_collections_raise_clean_errors(self):
        self.candidate["metrics"] = []
        with self.assertRaises(ValueError):
            self.evaluate()
        self.candidate = candidate_fixture()
        self.candidate["unknowns"] = "not-a-list"
        with self.assertRaises(ValueError):
            self.evaluate()

    def test_a5_calibration_failure_does_not_automatically_reject_candidate(self):
        self.candidate["a5_control_status"] = "failed"
        result = self.evaluate()
        self.assertEqual(result["tier"], "submission_recommended")

    def test_policy_is_digest_bound_successor(self):
        previous = POLICY["supersedes"]
        self.assertEqual(sha256_file(ROOT / previous["path"]), previous["sha256"])
        self.assertEqual(POLICY["status"], "frozen")


if __name__ == "__main__":
    unittest.main()
