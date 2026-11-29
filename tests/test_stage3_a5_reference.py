import hashlib
import tempfile
import unittest
from pathlib import Path

from stage1.util import read_json, sha256_file
from stage3.a5_reference import build_reference_package, construct_a5_tag_trim


ROOT = Path(__file__).resolve().parents[1]
POLICY_PATH = ROOT / "config" / "stage3_pilot_policy.json"
DRAFT_PATH = ROOT / "artifacts/stage2/a5-msa-control/request_draft.json"


def mapping():
    return {
        "chains": {
            "H": {"predicted_b_start": 2, "predicted_b_end": 5, "deposited_residue_count": 4},
            "L": {"predicted_b_start": 8, "predicted_b_end": 12, "deposited_residue_count": 5},
        },
        "mapped_variable_residue_count": 9,
        "other_nonvariable_residue_count": 3,
        "tag_residue_count": 6,
    }


class A5ConstructTests(unittest.TestCase):
    def test_exact_segmentation_and_sequence_digest(self):
        sequence = "ACDEFGHIKLMNPQRSTV"
        result = construct_a5_tag_trim(sequence, mapping())
        self.assertEqual(result["sequence"], "ACDEFGHIKLMN")
        self.assertEqual(result["length"], 12)
        self.assertEqual(result["expected_variable_residue_count"], 9)
        self.assertEqual(result["sequence_sha256"], hashlib.sha256(b"ACDEFGHIKLMN").hexdigest())
        self.assertEqual(result["removed_segments"][0]["start"], 13)
        self.assertEqual(result["removed_segments"][0]["end"], 18)
        self.assertEqual(result["removed_segments"][0]["sequence"], "PQRSTV")
        self.assertFalse(result["removed_segments"][0]["retained"])
        self.assertTrue(all(item["retained"] for item in result["sequence_segments"]))
        self.assertNotIn("purification_or_cloning_tag", {item["role"] for item in result["sequence_segments"]})

    def test_partition_count_mismatch_fails(self):
        document = mapping()
        document["tag_residue_count"] += 1
        with self.assertRaisesRegex(RuntimeError, "length does not match the verified partition"):
            construct_a5_tag_trim("ACDEFGHIKLMNPQRSTV", document)


class A5ReferencePackageTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.output = Path(self.temporary.name) / "reference"

    def tearDown(self):
        self.temporary.cleanup()

    def test_real_reference_package_contract(self):
        policy_digest = sha256_file(POLICY_PATH)
        summary = build_reference_package(ROOT, self.output)
        self.assertEqual(summary["status"], "reference_package_complete_a5_candidate_hold_for_evidence")
        self.assertTrue(summary["source_unchanged"])
        self.assertFalse(summary["submission_csv_created"])
        self.assertFalse(summary["new_provider_jobs_requested"])
        candidate = summary["candidate"]
        self.assertEqual(candidate["length"], 242)
        self.assertEqual(candidate["expected_variable_residue_count"], 220)
        self.assertEqual(candidate["removed_tag_residue_count"], 39)
        self.assertEqual(candidate["tier"], "hold_for_evidence")
        self.assertFalse(candidate["submission_recommended"])
        self.assertFalse(candidate["export_authorized"])
        self.assertIn("binder_fold", candidate["missing_metrics"])
        self.assertIn("independent_interface", candidate["missing_metrics"])
        self.assertIn("confirmation", candidate["missing_metrics"])
        self.assertEqual(candidate["intended_hotspot_direct_contacts"], 6)
        self.assertNotIn("direct_hotspot_contacts", candidate["weak_checks"])
        evaluation = read_json(self.output / "a5_construct_evaluation.json")
        self.assertEqual(evaluation["metrics"]["target_core_ca_rmsd_angstrom"], 0.0)
        self.assertEqual(len(evaluation["metrics"]["hotspots"]), 6)
        self.assertTrue(all(item["nearest_distance_angstrom"] <= 5.0 for item in evaluation["metrics"]["hotspots"]))
        self.assertTrue(all(item["source"] == "deposited_5LJY_A5_variable_domain_contact" for item in evaluation["metrics"]["hotspots"]))
        self.assertEqual(summary["current_boltzgen_result"]["candidate_count"], 20)
        self.assertEqual(summary["current_boltzgen_result"]["tier_counts"], {"hold_for_evidence": 11, "rejected": 9})
        self.assertEqual(summary["current_boltzgen_result"]["independent_validation_ready_candidate_ids"], [])

        draft = read_json(DRAFT_PATH)
        full_sequence = draft["settings"]["sequence"].rsplit(":", 1)[-1]
        candidates = read_json(self.output / "a5_construct_candidates.json")["candidates"]
        self.assertEqual(len(candidates), 1)
        constructed = candidates[0]
        self.assertEqual(constructed["sequence"], full_sequence[:242])
        self.assertEqual(constructed["sequence_sha256"], hashlib.sha256(full_sequence[:242].encode("ascii")).hexdigest())
        self.assertEqual(constructed["removed_segments"][0]["start"], 243)
        self.assertEqual(constructed["removed_segments"][0]["end"], 281)
        self.assertEqual(constructed["removed_segments"][0]["residue_count"], 39)
        self.assertNotIn("purification_or_cloning_tag", {item["role"] for item in constructed["sequence_segments"]})

        contact_map = read_json(self.output / "contact_map.json")
        self.assertTrue(contact_map["footprint_partition_verified_against_pose_review"])
        self.assertGreater(contact_map["pair_count"], 0)
        selected = {85, 86, 94, 95, 97, 100}
        self.assertTrue(selected.issubset({item["gc_position"] for item in contact_map["pairs"]}))
        for path in (
            "source_manifest.json",
            "a5_construct_candidates.json",
            "contact_map.json",
            "geometry_gates.json",
            "evaluation_metrics.schema.json",
            "a5_construct_evaluation.json",
        ):
            expected = summary["outputs"][path]["sha256"]
            self.assertEqual(sha256_file(self.output / path), expected)
        self.assertEqual(sha256_file(POLICY_PATH), policy_digest)
        self.assertFalse(list(self.output.glob("*.csv")))


if __name__ == "__main__":
    unittest.main()
