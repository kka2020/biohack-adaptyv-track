import hashlib
import tempfile
import unittest
from pathlib import Path

from stage1.util import read_json, write_json
from stage2.real_integration import run_real_integration
from stage2.real_records import RealIntegrationError, SourceDocuments
from test_stage2_common import POLICY, POLICY_PATH


class RealIntegrationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.run_dir = self.root / "gc"
        self.run_dir.mkdir()
        self.output = self.root / "out"
        self.sequence = "ACDE"
        self.sequence_digest = hashlib.sha256(self.sequence.encode("ascii")).hexdigest()
        self.backbone_digest = "1" * 64
        self.target_reference_digest = "2" * 64
        self.mpnn_request_digest = "3" * 64
        self.chai_request_digest = "4" * 64
        self.mpnn_archive = self.run_dir / "mpnn.zip"
        self.chai_archive = self.run_dir / "chai.zip"
        self.mpnn_archive.write_bytes(b"fixture-mpnn-archive")
        self.chai_archive.write_bytes(b"fixture-chai-archive")
        self.analysis = {
            "archive_and_member_digests_verified": True,
            "binder_residue_count": 4,
            "binder_target_pairs_below_2_angstrom": 0,
            "candidate_id": "gc_mpnn_001",
            "hotspots": [{
                "position": 234,
                "nearest_binder_distance_angstrom": 42.0,
                "nearest_binder_residue": 1,
                "binder_residues_within_10_angstrom": [],
                "binder_residues_within_5_angstrom": [],
            }],
            "interpretation": "No confident intended interface was found.",
            "metrics": {"ipSAE_AB_min": 0.0, "iptm": 0.1},
            "minimum_binder_target_distance_angstrom": 4.0,
            "promote_for_binder_alone": False,
            "single_seed_single_sample_not_independent_validation": True,
            "status": "do_not_promote_interface_evidence_insufficient",
        }
        self.candidates = {
            "schema_version": 1,
            "candidates": [{
                "bare_sequence": True,
                "candidate_id": "gc_mpnn_001",
                "charged_fraction": 0.5,
                "cysteine_free": True,
                "evidence_status": "real_observed_sequence_design_unvalidated_binding",
                "hydrophobic_fraction": 0.25,
                "length": 4,
                "liability_flags": ["Fixture liability caveat"],
                "longest_homopolymer": 1,
                "maximum_single_residue_fraction": 0.25,
                "nll_loss": 1.2,
                "overall_confidence": 0.3,
                "sequence": self.sequence,
                "sequence_recovery": 0.0,
                "sha256": self.sequence_digest,
                "single_chain": True,
                "source_backbone_sha256": self.backbone_digest,
                "source_header": "fixture-only",
                "source_job": "mpnn-job",
                "standard_alphabet": True,
            }],
            "caveats": [
                "Real sequence design is not measured binding.",
                "No complex or binder-alone structure prediction has been run yet.",
            ],
            "source": {
                "archive_sha256": hashlib.sha256(self.mpnn_archive.read_bytes()).hexdigest(),
                "result_archive": "gc/mpnn.zip",
                "target_reference_sequence_sha256": self.target_reference_digest,
            },
            "status": "sequences_ready_for_complex_prediction",
        }
        self.summary = {
            "analyses": {"gc_mpnn_001": self.analysis},
            "plain_language": "No candidate is promoted.",
            "promoted_candidates": [],
            "status": "no_candidates_promoted",
        }
        self.write("candidates.json", self.candidates)
        self.write("chai_analysis_summary.json", self.summary)
        self.write("chai_001_analysis.json", self.analysis)
        self.write("proteinmpnn_live_record.json", {
            "approval_id": "MPNN-APPROVAL",
            "cap_status": "within_cap",
            "input_sha256": self.backbone_digest,
            "live_submitted": True,
            "output_inventory": {
                "archive_path": "gc/mpnn.zip",
                "archive_sha256": hashlib.sha256(self.mpnn_archive.read_bytes()).hexdigest(),
            },
            "request_digest": self.mpnn_request_digest,
            "submission": {"job_name": "mpnn-job"},
            "terminal_job": {"JobName": "mpnn-job", "JobStatus": "Complete"},
        })
        self.write("proteinmpnn_normalized_approval.json", {
            "approval_id": "MPNN-APPROVAL",
            "approved": True,
            "input_sha256": self.backbone_digest,
            "job_name": "mpnn-job",
            "normalized_request_digest": self.mpnn_request_digest,
        })
        self.write("backbone_analysis.json", {"result_archive": {"backbone_pdb_sha256": self.backbone_digest}})
        self.write("chai_001_live_record.json", {
            "approval_id": "CHAI-APPROVAL",
            "candidate_id": "gc_mpnn_001",
            "cap_status": "within_cap",
            "input_sha256": self.sequence_digest,
            "live_submitted": True,
            "normalized_settings_redacted": {"sequence": "TARGET:" + self.sequence},
            "output_inventory": {
                "analysis_path": "gc/chai_001_analysis.json",
                "archive_path": "gc/chai.zip",
                "archive_sha256": hashlib.sha256(self.chai_archive.read_bytes()).hexdigest(),
            },
            "request_digest": self.chai_request_digest,
            "submission": {"job_name": "chai-job"},
            "terminal_job": {"JobName": "chai-job", "JobStatus": "Complete"},
        })
        self.write("chai_001_corrected_approval.json", {
            "approval_id": "CHAI-APPROVAL",
            "approved": True,
            "candidate_id": "gc_mpnn_001",
            "candidate_sha256": self.sequence_digest,
            "job_name": "chai-job",
            "live_submitted": True,
            "normalized_request_digest": self.chai_request_digest,
            "target_reference_sha256": self.target_reference_digest,
        })
        self.write("a5_control_request_draft.json", {"job_name": "a5-job"})
        self.write("decoy_001_request_draft.json", {"job_name": "decoy-job", "source_candidate": "gc_mpnn_001"})
        self.write("monomer_001_request_draft.json", {"job_name": "monomer-job", "candidate_id": "gc_mpnn_001"})
        write_json(self.root / "target_config.json", {
            "hotspot_validation": {
                "all_decision_required_hotspots_present_with_observed_coordinates": True,
                "status": "provisional_verified",
            },
            "input_provenance": {"evaluation_target_sha256": POLICY["scope"]["target"]["sha256"]},
            "target_sha256": POLICY["scope"]["target"]["sha256"],
        })

    def tearDown(self):
        self.temporary.cleanup()

    def write(self, name, document):
        write_json(self.run_dir / name, document)

    def run_integration(self):
        return run_real_integration(self.root, "gc", self.output, POLICY_PATH, "target_config.json")

    def test_static_real_candidate_is_adapted_without_submission_or_promotion_upgrade(self):
        summary = self.run_integration()
        self.assertEqual(summary["status"], "evaluation_complete_no_submission_csv")
        self.assertTrue(summary["source_unchanged"])
        self.assertFalse(summary["submission_csv_created"])
        self.assertFalse(summary["control_results_used"])
        records = read_json(self.output / "candidate_records.json")
        self.assertEqual(len(records), 1)
        record = records[0]
        self.assertEqual(record["evidence_status"], "real_observed")
        self.assertEqual(record["source_promotion"]["promoted"], False)
        self.assertEqual(record["metrics"]["chai_ipSAE_AB_min"], 0.0)
        self.assertEqual(record["metrics"]["proteinmpnn_sequence_recovery"], 0.0)
        self.assertEqual(record["evaluations"]["complex_prediction"]["state"], "weak")
        self.assertEqual(record["evaluations"]["intended_epitope_check"]["state"], "weak")
        self.assertNotIn("No complex or binder-alone structure prediction has been run yet.", record["caveats"])
        self.assertTrue(any("Policy eligibility is not scientific promotion" in item for item in record["caveats"]))
        evaluation = read_json(self.output / "evaluation.json")
        result = evaluation["results"][0]
        self.assertEqual(result["tier"], "A_evaluated")
        self.assertEqual(result["metrics"]["chai_ipSAE_AB_min"], 0.0)
        self.assertIn("complex_prediction", result["caveat_ledger"]["weak_checks"])
        self.assertIn("intended_epitope_check", result["caveat_ledger"]["weak_checks"])
        matrix = read_json(self.output / "control_interpretation_matrix.json")
        self.assertTrue(matrix["predeclared_before_control_result_review"])
        self.assertFalse(matrix["control_results_read"])
        self.assertEqual(matrix["controls"]["A5_control"]["status"], "unresolved")
        self.assertEqual(matrix["controls"]["reversed_sequence_decoy"]["status"], "unresolved")
        self.assertEqual(matrix["controls"]["binder_alone"]["status"], "unresolved")
        self.assertFalse(list(self.output.glob("*.csv")))
        self.assertIn("gc/a5_control_request_draft.json", summary["source"]["source_digests"])

    def test_sequence_digest_mismatch_stops_before_output(self):
        self.candidates["candidates"][0]["sha256"] = "0" * 64
        self.write("candidates.json", self.candidates)
        with self.assertRaisesRegex(RealIntegrationError, "Sequence digest mismatch"):
            self.run_integration()
        self.assertFalse((self.output / "evaluation.json").exists())

    def test_chai_request_digest_mismatch_stops_integration(self):
        document = read_json(self.run_dir / "chai_001_corrected_approval.json")
        document["normalized_request_digest"] = "0" * 64
        self.write("chai_001_corrected_approval.json", document)
        with self.assertRaisesRegex(RealIntegrationError, "Chai request digest mismatch"):
            self.run_integration()

    def test_summary_and_individual_analysis_mismatch_stops_integration(self):
        self.summary["analyses"]["gc_mpnn_001"]["metrics"]["ipSAE_AB_min"] = 1.0
        self.write("chai_analysis_summary.json", self.summary)
        with self.assertRaisesRegex(RealIntegrationError, "Summary and individual Chai analyses differ"):
            self.run_integration()

    def test_source_change_is_detected(self):
        source = SourceDocuments(self.root)
        source.load("gc/candidates.json")
        self.candidates["status"] = "changed_after_snapshot"
        self.write("candidates.json", self.candidates)
        with self.assertRaisesRegex(RealIntegrationError, "Source changed during integration"):
            source.assert_unchanged()


if __name__ == "__main__":
    unittest.main()
