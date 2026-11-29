import tempfile
import unittest
from pathlib import Path

from Bio.PDB import PDBParser

from stage1.util import read_json, sha256_file
from stage3.offline_reset import build_offline_reset


ROOT = Path(__file__).resolve().parents[1]
OLD_TARGET = ROOT / "artifacts/stage1/audit-e293c149206e3e48/target_hackathon/target_5LJY_gc.pdb"


class OfflineResetTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.output = Path(self.temporary.name) / "reset"

    def tearDown(self):
        self.temporary.cleanup()

    def test_disulfide_aware_site_and_fixed_target_plan(self):
        old_digest = sha256_file(OLD_TARGET)
        old_atoms = [line for line in OLD_TARGET.read_text(encoding="ascii").splitlines() if line.startswith(("ATOM", "HETATM"))]
        summary = build_offline_reset(ROOT, self.output)
        self.assertEqual(summary["selected_hotspots"], [245, 246, 247, 248])
        self.assertEqual(summary["provider_jobs_created"], 0)
        self.assertEqual(sha256_file(OLD_TARGET), old_digest)

        reset = read_json(self.output / "target_reset.json")
        self.assertTrue(reset["source_unchanged"])
        old_site = reset["site_comparison"]["historical_234_235_237"]
        new_site = reset["site_comparison"]["reset_245_246_247_248"]
        self.assertEqual(old_site["alanine_scanning_key_count"], 1)
        self.assertEqual(old_site["disulfide_annotated_hotspots"], [237])
        self.assertEqual(new_site["alanine_scanning_key_count"], 4)
        self.assertEqual(new_site["disulfide_annotated_hotspots"], [])
        self.assertGreater(new_site["minimum_car"], old_site["minimum_car"])
        self.assertEqual(len(reset["disulfides"]), 10)

        target_path = self.output / "target_5LJY_gc_disulfide_aware.pdb"
        text = target_path.read_text(encoding="ascii")
        self.assertEqual([line for line in text.splitlines() if line.startswith(("ATOM", "HETATM"))], old_atoms)
        self.assertEqual(len([line for line in text.splitlines() if line.startswith("SSBOND")]), 10)
        self.assertNotEqual(sha256_file(target_path), old_digest)
        structure = PDBParser(QUIET=True).get_structure("reset", target_path)[0]
        residues = {residue.id[1]: residue for residue in structure["A"].get_residues() if residue.id[0] == " "}
        self.assertEqual(len(residues), 374)
        self.assertAlmostEqual(float((residues[103]["SG"].coord - residues[237]["SG"].coord).dot(residues[103]["SG"].coord - residues[237]["SG"].coord) ** 0.5), 2.034, places=3)

        plan = read_json(self.output / "fixed_target_control_plan.json")
        self.assertTrue(plan["protocol"]["experimental_target_template_required"])
        self.assertFalse(plan["protocol"]["whole_target_folding_from_sequence_required"])
        self.assertFalse(plan["protocol"]["known_a5_pose_template_supplied"])
        self.assertEqual(plan["positive_control"]["length"], 242)
        self.assertEqual(plan["target"]["sha256"], sha256_file(target_path))
        self.assertFalse(plan["provider_request_normalized"])
        self.assertFalse(plan["provider_submission_authorized"])
        self.assertEqual(plan["provider_jobs_created"], 0)


if __name__ == "__main__":
    unittest.main()
