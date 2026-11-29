import unittest
from pathlib import Path

from stage1.util import read_json, sha256_file


ROOT = Path(__file__).resolve().parents[1]
CURRENT_DOCUMENTS = [
    "AGENTS.md",
    "TEAMMATE_HANDOFF.md",
    "ROADMAP_STAGE3.md",
    "IMPLEMENTATION_HANDOFF.md",
    "docs/A5_GUIDED_EVALUATION_STRATEGY.md",
    "docs/A5_REFERENCE_PACKAGE_SCHEMA.md",
]


class Stage3DocumentationTests(unittest.TestCase):
    def test_current_documents_report_mixed_control_outcome(self):
        for relative in CURRENT_DOCUMENTS:
            with self.subTest(document=relative):
                text = (ROOT / relative).read_text(encoding="utf-8")
                self.assertIn("contact_rule_passed_full_pose_uncertified", text)
                self.assertIn("19.88", text)
                self.assertIn("16.61", text)
                self.assertIn("b949e7d638b817acb1957837a2286d0e0b501936b43cf29021d1e03bb12ee021", text)

    def test_latest_pointer_and_manifest_resolve(self):
        latest = read_json(ROOT / "artifacts/stage3/latest.json")
        manifest_path = ROOT / latest["path"]
        self.assertTrue(manifest_path.is_file())
        self.assertEqual(sha256_file(manifest_path), latest["sha256"])
        self.assertEqual(latest["status"], "contact_rule_passed_full_pose_uncertified_no_generation")
        self.assertEqual(latest["active_jobs"], [])
        self.assertFalse(latest["candidate_submission_recommended"])
        self.assertEqual(latest["submission_ready_sequences"], 0)
        manifest = read_json(manifest_path)
        self.assertEqual(manifest["status"], latest["status"])
        self.assertEqual(manifest["active_job_records"], [])

    def test_manifest_inventories_match_current_bytes(self):
        latest = read_json(ROOT / "artifacts/stage3/latest.json")
        manifest = read_json(ROOT / latest["path"])
        for section in ("code_and_test_inventory", "documentation_inventory"):
            for item in manifest[section]:
                self.assertEqual(sha256_file(ROOT / item["path"]), item["sha256"], item["path"])

    def test_manifest_and_review_metrics_match(self):
        latest = read_json(ROOT / "artifacts/stage3/latest.json")
        manifest = read_json(ROOT / latest["path"])
        review = read_json(ROOT / "artifacts/stage3/fixed-target-review/fixed_target_control_review.json")
        control = manifest["fixed_target_control"]
        self.assertEqual(control["job_name"], review["job_name"])
        self.assertEqual(control["request_digest"], review["request_digest"])
        self.assertEqual(control["archive_sha256"], review["archive"]["sha256"])
        self.assertEqual(control["status"], review["status"])
        self.assertEqual(control["metrics"]["hotspots_with_variable_domain_contact_within_5_angstrom"], 5)
        self.assertEqual(control["metrics"]["deposited_pairs_recovered_within_deposited_cutoff"], 136)
        self.assertAlmostEqual(control["metrics"]["target_global_ca_rmsd_angstrom"], review["metrics"]["target_global_ca_rmsd_angstrom"])
        self.assertAlmostEqual(control["metrics"]["a5_interface_ca_rmsd_after_target_fit_angstrom"], review["metrics"]["a5_interface_ca_rmsd_after_target_fit_angstrom"])
        self.assertFalse(control["generation_authorized"])

    def test_offline_review_command_is_documented(self):
        text = (ROOT / "AGENTS.md").read_text(encoding="utf-8")
        self.assertIn("stage3.fixed_target_control_review", text)
        self.assertIn("stage3.fixed_target_control --root", text)
        self.assertIn("stage3.offline_reset", text)


if __name__ == "__main__":
    unittest.main()
