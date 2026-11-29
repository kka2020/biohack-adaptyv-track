import copy
import unittest

from stage2.candidates import attach_sequence_preflight, build_candidate_record
from stage2.evaluation_policy import evaluate_candidate
from stage2.sequence import sequence_preflight
from test_stage2_common import POLICY, candidate_record


class CandidateRecordTests(unittest.TestCase):
    def test_builder_binds_policy_target_and_deep_copies_metadata(self):
        provenance = {"run_id": "fixture", "source_path": "fixture", "input_sha256": "1" * 64, "output_sha256": "2" * 64}
        provider = {"used": False}
        record = build_candidate_record(
            candidate_id="fixture",
            sequence="ACDE",
            policy=POLICY,
            provenance=provenance,
            provider=provider,
            work_completed="Fixture only",
            evidence_status="computed_provisional",
            target_coordinates_verified=True,
        )
        self.assertEqual(record["target"]["sha256"], POLICY["scope"]["target"]["sha256"])
        self.assertEqual(record["evidence_status"], "computed_provisional")
        record["provenance"]["run_id"] = "changed"
        record["provider"]["used"] = True
        self.assertEqual(provenance["run_id"], "fixture")
        self.assertFalse(provider["used"])

    def test_builder_requires_explicit_evidence_status(self):
        with self.assertRaises(TypeError):
            build_candidate_record(
                candidate_id="fixture",
                sequence="ACDE",
                policy=POLICY,
                provenance={},
                provider={},
                work_completed="Fixture only",
                target_coordinates_verified=True,
            )

    def test_preflight_attachment_is_provisional_non_mutating_and_changes_tier(self):
        record = candidate_record()
        original = copy.deepcopy(record)
        result = attach_sequence_preflight(record, sequence_preflight(record["sequence"]))
        self.assertEqual(record, original)
        self.assertEqual(result["evaluations"]["developability"]["evidence_status"], "computed_provisional")
        self.assertEqual(evaluate_candidate(record, POLICY)["tier"], "C_generated_unscreened")
        evaluation = evaluate_candidate(result, POLICY)
        self.assertEqual(evaluation["tier"], "B_partially_evaluated")
        self.assertIn("sequence_length", evaluation["metrics"])
        self.assertTrue(evaluation["caveat_ledger"]["interpretation_limitations"])

    def test_preflight_refuses_to_overwrite_existing_developability(self):
        record = candidate_record(evaluations={"developability": {"evidence_status": "real_observed", "state": "completed"}})
        with self.assertRaisesRegex(ValueError, "Refusing to overwrite"):
            attach_sequence_preflight(record, sequence_preflight(record["sequence"]))

    def test_unverified_target_coordinates_remain_a_hard_stop(self):
        record = candidate_record()
        record["target"]["hotspots_present_with_observed_coordinates"] = False
        result = evaluate_candidate(record, POLICY)
        self.assertIn("hotspots_missing_coordinates", result["hard_stops"])


class SequencePreflightTests(unittest.TestCase):
    def test_diverse_sequence_has_real_computed_metrics_and_no_hard_stop(self):
        record = candidate_record()
        result = sequence_preflight(record["sequence"])
        self.assertTrue(result["valid"])
        self.assertTrue(result["submission_eligible"])
        self.assertEqual(result["metrics"]["sequence_length"], 70)
        self.assertEqual(result["metrics"]["sequence_cysteine_count"], 4)
        self.assertEqual(result["metrics"]["sequence_distinct_residues"], 20)
        self.assertFalse([flag for flag in result["flags"] if flag["severity"] == "hard_stop"])

    def test_invalid_sequences_fail_format_validation(self):
        for sequence in (None, "", "aaaa", "AAAA/BBBB", "AAAA*", "A" * 251):
            with self.subTest(sequence=sequence):
                result = sequence_preflight(sequence)
                self.assertFalse(result["valid"])
                self.assertFalse(result["submission_eligible"])
                self.assertTrue(any(flag["severity"] == "hard_stop" for flag in result["flags"]))

    def test_duplicate_is_an_export_stop_not_a_sequence_format_failure(self):
        result = sequence_preflight("ACDE", {"ACDE"})
        self.assertTrue(result["valid"])
        self.assertFalse(result["submission_eligible"])
        self.assertEqual(result["state"], "completed")
        self.assertIn("duplicate_sequence", {flag["id"] for flag in result["flags"]})

    def test_low_complexity_and_homopolymer_are_advisory_only(self):
        result = sequence_preflight("DDDDDD")
        self.assertTrue(result["valid"])
        self.assertEqual(result["state"], "completed")
        self.assertEqual(result["metrics"]["sequence_max_homopolymer"], 6)
        self.assertEqual({flag["id"] for flag in result["flags"]}, {"homopolymer", "low_complexity"})
        self.assertTrue(all(flag["severity"] == "advisory" for flag in result["flags"]))

    def test_hydrophobic_run_is_advisory_and_zero_when_absent(self):
        result = sequence_preflight("AVILMF")
        self.assertEqual(result["metrics"]["sequence_max_hydrophobic_run"], 6)
        self.assertEqual(result["metrics"]["sequence_hydrophobic_fraction"], 1.0)
        self.assertIn("hydrophobic_run", {flag["id"] for flag in result["flags"]})
        self.assertEqual(sequence_preflight("DDEE")["metrics"]["sequence_max_hydrophobic_run"], 0)

    def test_charge_and_maximum_length_are_deterministic(self):
        self.assertEqual(sequence_preflight("KKRDE")["metrics"]["sequence_net_charge"], 1)
        self.assertTrue(sequence_preflight("A" * 250)["valid"])
        self.assertFalse(sequence_preflight("A" * 251)["valid"])


if __name__ == "__main__":
    unittest.main()
