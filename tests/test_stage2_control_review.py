import hashlib
import tempfile
import unittest
from pathlib import Path

from stage1.util import read_json, write_json
from stage2.control_matrix import build_control_matrix
from stage2.control_review import run_control_review
from stage2.real_records import RealIntegrationError


class ControlReviewTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.run_dir = self.root / "gc"
        self.run_dir.mkdir()
        self.output = self.root / "out"
        self.sequence = "ACDE"
        write_json(self.run_dir / "candidates.json", {"candidates": [{"candidate_id": "gc_mpnn_001", "sequence": self.sequence}]})
        self.a5_analysis = {
            "archive_and_member_digests_verified": True,
            "control_passed": False,
            "footprint_coverage_within_10_angstrom": 0.79,
            "interpretation": "Physical A5 pose is present but confidence is zero.",
            "metrics": {"ipSAE_AB": 0.0, "avg_plddt": 0.66},
            "physical_pose_present_by_provisional_50_percent_rule": True,
            "pipeline_usable_for_candidate_ranking": False,
            "status": "physical_pose_present_but_ipsae_zero",
        }
        self.decoy_analysis = {
            "archive_and_member_digests_verified": True,
            "control_interpretation": "The decoy is weak, but A5 does not validate the pipeline.",
            "expected_decoy_result_observed": True,
            "experimental_negative": False,
            "metrics": {"ipSAE_AB": 0.0},
            "status": "decoy_ipsae_zero_expected_but_control_not_validating",
        }
        self.monomer_analysis = {
            "archive_and_member_digests_verified": True,
            "candidate_id": "gc_mpnn_001",
            "interpretation": "Plausible fold, but binding is unsupported.",
            "metrics": {"avg_plddt": 0.78, "avg_pae": 7.0},
            "self_consistency_ca_rmsd_angstrom": 2.477,
            "status": "monomer_fold_plausible_but_binding_unsupported",
        }
        self.write("a5_control_analysis.json", self.a5_analysis)
        self.write("decoy_001_analysis.json", self.decoy_analysis)
        self.write("monomer_001_analysis.json", self.monomer_analysis)
        self.job("a5_control", "a5-job", "A5-APPROVAL", "TARGET:A5", True)
        self.job("decoy_001", "decoy-job", "DECOY-APPROVAL", "TARGET:" + self.sequence[::-1], True)
        self.job("monomer_001", "monomer-job", "MONOMER-APPROVAL", self.sequence, False, approval_name="monomer_001_corrected_v2_approval.json")
        matrix = build_control_matrix(
            {"job_name": "a5-job"},
            {"job_name": "decoy-job", "source_candidate": "gc_mpnn_001"},
            {"job_name": "monomer-job", "candidate_id": "gc_mpnn_001"},
            "2026-01-01T00:00:00Z",
        )
        write_json(self.root / "matrix.json", matrix)
        write_json(self.root / "candidate_evaluation.json", {"fixture": True})

    def tearDown(self):
        self.temporary.cleanup()

    def write(self, name, document):
        write_json(self.run_dir / name, document)

    def job(self, prefix, job_name, approval_id, sequence, run_ipsae, approval_name=None):
        analysis_name = prefix + "_analysis.json"
        archive_name = prefix + "_results.zip"
        archive = self.run_dir / archive_name
        archive.write_bytes(("fixture-" + prefix).encode())
        live_name = prefix + "_live_record.json"
        if approval_name is None:
            approval_name = prefix + "_normalized_approval.json"
        request_digest = hashlib.sha256(job_name.encode()).hexdigest()
        self.write(live_name, {
            "approval_id": approval_id,
            "cap_status": "within_cap",
            "live_submitted": True,
            "normalized_settings_redacted": {"runIpsae": run_ipsae, "sequence": sequence},
            "output_inventory": {
                "analysis_path": "gc/" + analysis_name,
                "archive_path": "gc/" + archive_name,
                "archive_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
            },
            "request_digest": request_digest,
            "submission": {"job_name": job_name},
            "terminal_job": {"JobName": job_name, "JobStatus": "Complete"},
        })
        self.write(approval_name, {
            "approval_id": approval_id,
            "approved": True,
            "job_name": job_name,
            "live_submitted": True,
            "normalized_request_digest": request_digest,
        })

    def run_review(self):
        return run_control_review(self.root, "gc", self.output, "matrix.json", "candidate_evaluation.json")

    def test_observed_control_outcomes_preserve_no_submission_and_calibration_caveat(self):
        matrix_bytes = (self.root / "matrix.json").read_bytes()
        candidate_bytes = (self.root / "candidate_evaluation.json").read_bytes()
        summary = self.run_review()
        self.assertEqual(summary["status"], "control_failed_no_candidate_submission")
        self.assertFalse(summary["candidate_submission_recommended"])
        self.assertTrue(summary["candidate_evaluation_unchanged"])
        result = read_json(self.output / "control_results.json")
        self.assertEqual(result["controls"]["A5_control"]["selected_matrix_outcome"]["observation"], "A5 also has ipSAE zero or no intended interface")
        self.assertEqual(result["controls"]["reversed_sequence_decoy"]["selected_matrix_outcome"]["observation"], "The decoy receives a weak interface score")
        self.assertEqual(result["controls"]["binder_alone"]["selected_matrix_outcome"]["observation"], "Binder-alone structure is self-consistent with the designed backbone")
        self.assertTrue(result["candidate_promotion_blocked_by_failed_control"])
        self.assertFalse(result["candidate_tiers_changed"])
        self.assertEqual(result["calibration_discrepancy"]["cause"], "unresolved")
        self.assertEqual(result["calibration_discrepancy"]["ipSAE"], 0.0)
        self.assertEqual((self.root / "matrix.json").read_bytes(), matrix_bytes)
        self.assertEqual((self.root / "candidate_evaluation.json").read_bytes(), candidate_bytes)

    def test_hypothetical_a5_pass_does_not_auto_promote(self):
        self.a5_analysis["control_passed"] = True
        self.a5_analysis["pipeline_usable_for_candidate_ranking"] = True
        self.a5_analysis["metrics"]["ipSAE_AB"] = 0.5
        self.a5_analysis["status"] = "control_passed"
        self.write("a5_control_analysis.json", self.a5_analysis)
        self.run_review()
        result = read_json(self.output / "control_results.json")
        self.assertEqual(result["status"], "controls_reviewed_no_automatic_promotion")
        self.assertFalse(result["candidate_submission_recommended"])
        self.assertEqual(result["controls"]["A5_control"]["selected_matrix_outcome"]["observation"], "A confident intended A5 interface is recovered")

    def test_strong_decoy_selects_nonspecific_scoring_warning(self):
        self.decoy_analysis["expected_decoy_result_observed"] = False
        self.decoy_analysis["metrics"]["ipSAE_AB"] = 0.6
        self.write("decoy_001_analysis.json", self.decoy_analysis)
        self.run_review()
        result = read_json(self.output / "control_results.json")
        self.assertEqual(result["controls"]["reversed_sequence_decoy"]["selected_matrix_outcome"]["observation"], "The decoy receives a strong intended-interface score")

    def test_inconsistent_monomer_selects_fold_caveat(self):
        self.monomer_analysis["status"] = "monomer_fold_inconsistent"
        self.write("monomer_001_analysis.json", self.monomer_analysis)
        self.run_review()
        result = read_json(self.output / "control_results.json")
        self.assertEqual(result["controls"]["binder_alone"]["selected_matrix_outcome"]["observation"], "Binder-alone structure is inconsistent with the designed backbone")

    def test_failed_control_job_fails_closed(self):
        document = read_json(self.run_dir / "a5_control_live_record.json")
        document["terminal_job"]["JobStatus"] = "Failed"
        self.write("a5_control_live_record.json", document)
        with self.assertRaisesRegex(RealIntegrationError, "Control job is not complete"):
            self.run_review()
        self.assertFalse((self.output / "control_results.json").exists())

    def test_control_request_digest_mismatch_fails_closed(self):
        document = read_json(self.run_dir / "a5_control_normalized_approval.json")
        document["normalized_request_digest"] = "0" * 64
        self.write("a5_control_normalized_approval.json", document)
        with self.assertRaisesRegex(RealIntegrationError, "Control request digest mismatch"):
            self.run_review()

    def test_archive_digest_mismatch_fails_closed(self):
        (self.run_dir / "a5_control_results.zip").write_bytes(b"changed")
        with self.assertRaisesRegex(RealIntegrationError, "Archive digest mismatch"):
            self.run_review()


if __name__ == "__main__":
    unittest.main()
