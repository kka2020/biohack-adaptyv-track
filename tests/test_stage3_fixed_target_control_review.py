import copy
import unittest
from pathlib import Path

import numpy as np
from Bio.PDB import Chain, MMCIFParser, Model

from stage3.fixed_target_control_review import calculate_pose_metrics, _load_residue_map


ROOT = Path(__file__).resolve().parents[1]


class FixedTargetControlReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.deposited = list(MMCIFParser(QUIET=True).get_structure("5LJY", ROOT / "data/snapshots/5LJY/27fb2599c3cf2959e180b9ebcb727a06a69c6de84e74b6936f06c2aff5ee62c9-5LJY.cif"))[0]
        cls.rows = _load_residue_map(ROOT / "artifacts/stage3/fixed-target-preflight/control_residue_map.tsv")
        from stage1.util import read_json
        cls.contacts = read_json(ROOT / "artifacts/stage3/a5-reference-reset/contact_map.json")

    def predicted_from_deposited(self):
        model = Model.Model(0)
        model.add(copy.deepcopy(self.deposited["A"]))
        binder = Chain.Chain("B")
        deposited_by_key = {
            (chain_name, residue.id[1], residue.id[2].strip()): residue
            for chain_name in ("H", "L") for residue in self.deposited[chain_name].get_residues()
        }
        for row in self.rows:
            if row["predicted_chain"] != "B":
                continue
            if row["construct_role"].endswith("variable_domain"):
                key = (row["deposited_chain"], int(row["deposited_residue_id"]), row["deposited_insertion_code"].strip())
                residue = copy.deepcopy(deposited_by_key[key])
            else:
                residue = copy.deepcopy(self.deposited["A"][234])
                for atom in residue.get_atoms():
                    atom.coord = atom.coord + np.asarray([1000.0, 0.0, 0.0])
            residue.detach_parent()
            residue.id = (" ", int(row["predicted_position"]), " ")
            binder.add(residue)
        model.add(binder)
        return model

    def test_deposited_geometry_passes_known_answer(self):
        metrics = calculate_pose_metrics(self.predicted_from_deposited(), self.rows, self.contacts, self.deposited)
        self.assertEqual(metrics["hotspots_with_variable_domain_contact_within_5_angstrom"], 6)
        self.assertGreater(metrics["deposited_pairs_recovered_within_deposited_cutoff"], 0)
        self.assertAlmostEqual(metrics["target_global_ca_rmsd_angstrom"], 0.0, places=6)
        self.assertAlmostEqual(metrics["a5_variable_domain_ca_rmsd_after_target_fit_angstrom"], 0.0, places=6)
        self.assertAlmostEqual(metrics["a5_separate_domain_ca_rmsd_angstrom"]["H"], 0.0, places=6)
        self.assertAlmostEqual(metrics["a5_separate_domain_ca_rmsd_angstrom"]["L"], 0.0, places=6)

    def test_displaced_a5_fails_despite_perfect_target_alignment(self):
        predicted = self.predicted_from_deposited()
        for atom in predicted["B"].get_atoms():
            atom.coord = atom.coord + np.asarray([50.0, 0.0, 0.0])
        metrics = calculate_pose_metrics(predicted, self.rows, self.contacts, self.deposited)
        self.assertEqual(metrics["hotspots_with_variable_domain_contact_within_5_angstrom"], 0)
        self.assertEqual(metrics["deposited_pairs_recovered_within_deposited_cutoff"], 0)
        self.assertAlmostEqual(metrics["target_global_ca_rmsd_angstrom"], 0.0, places=6)
        self.assertAlmostEqual(metrics["a5_variable_domain_ca_rmsd_after_target_fit_angstrom"], 50.0, places=5)

    def test_real_contact_rule_pass_does_not_certify_full_pose(self):
        from stage1.util import read_json
        review = read_json(ROOT / "artifacts/stage3/fixed-target-review/fixed_target_control_review.json")
        self.assertEqual(review["status"], "contact_rule_passed_full_pose_uncertified")
        self.assertTrue(review["control_passed"])
        self.assertFalse(review["full_pose_certified"])
        self.assertTrue(review["custom_gc_template_used"])
        self.assertEqual(review["metrics"]["hotspots_with_variable_domain_contact_within_5_angstrom"], 5)
        self.assertGreater(review["metrics"]["target_global_ca_rmsd_angstrom"], 10.0)
        self.assertGreater(review["metrics"]["a5_interface_ca_rmsd_after_target_fit_angstrom"], 10.0)
        self.assertEqual(review["metrics"]["binder_target_heavy_atom_pairs_below_2_angstrom"], 0)
        self.assertGreater(review["confidence_diagnostics"]["ipSAE_interface"], 0.2)
        self.assertFalse(review["generation_authorized"])
        self.assertFalse(review["new_provider_jobs_requested"])


if __name__ == "__main__":
    unittest.main()
