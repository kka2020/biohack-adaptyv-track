import unittest

import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

from stage2.pose_review import calculate_pose_metrics, map_a5_variable_domains
from stage2.source_documents import RealIntegrationError


class PoseReviewTests(unittest.TestCase):
    def residue(self, position, name, coordinates, insertion=" "):
        residue = Residue((" ", position, insertion), name, "")
        residue.add(Atom("CA", np.asarray(coordinates, dtype=float), 20.0, 1.0, " ", "CA", position, "C"))
        return residue

    def models(self, target_mismatch=False):
        deposited = Structure("deposited")
        deposited_model = Model(0)
        deposited.add(deposited_model)
        predicted = Structure("predicted")
        predicted_model = Model(0)
        predicted.add(predicted_model)
        deposited_chains = {
            "A": [(1, "ALA", (0, 0, 0)), (2, "GLY", (3.8, 0, 0)), (3, "SER", (7.6, 0, 0))],
            "H": [(1, "GLN", (0, 4, 0)), (2, "VAL", (3.8, 4, 0)), (3, "LEU", (7.6, 4, 0))],
            "L": [(2, "SER", (0, 8, 0)), (3, "ASP", (3.8, 8, 0)), (4, "ALA", (7.6, 8, 0))],
        }
        for chain_id, rows in deposited_chains.items():
            chain = Chain(chain_id)
            deposited_model.add(chain)
            for position, name, coordinates in rows:
                chain.add(self.residue(position, name, coordinates))
        predicted_a = Chain("A")
        predicted_model.add(predicted_a)
        for position, name, coordinates in deposited_chains["A"]:
            predicted_a.add(self.residue(position, "THR" if target_mismatch and position == 2 else name, np.asarray(coordinates) + (10, 0, 0)))
        predicted_b = Chain("B")
        predicted_model.add(predicted_b)
        rows = [
            (1, "MET", (50, 50, 50)),
            (2, "GLN", (30, 4, 0)),
            (3, "VAL", (33.8, 4, 0)),
            (4, "LEU", (37.6, 4, 0)),
            (5, "GLY", (50, 50, 50)),
            (6, "GLY", (50, 50, 50)),
            (7, "SER", (30, 8, 0)),
            (8, "ASP", (33.8, 8, 0)),
            (9, "ALA", (37.6, 8, 0)),
            (10, "TRP", (13.8, 1, 0)),
        ]
        for position, name, coordinates in rows:
            predicted_b.add(self.residue(position, name, coordinates))
        return deposited_model, predicted_model

    def inputs(self):
        deposited, predicted = self.models()
        contact = {
            "gc_auth_seq_id": "2",
            "gc_insertion_code": "",
            "a5_auth_asym_id": "H",
            "a5_auth_seq_id": "2",
            "a5_insertion_code": "",
            "distance_angstrom": 4.0,
        }
        contacts = {"pdb_id": "5LJY", "cutoffs": {cutoff: {"contacts": [dict(contact)]} for cutoff in ("4.0", "4.5", "5.0")}}
        rows = [
            {"pdb_id": "5LJY", "auth_asym_id": "A", "coordinate_status": "observed", "auth_seq_id": str(position), "insertion_code": "", "gc_position": str(position), "expected_residue": letter}
            for position, letter in ((1, "A"), (2, "G"), (3, "S"))
        ]
        pae = np.full((13, 13), 20.0)
        return deposited, predicted, contacts, pae, rows

    def test_direct_pose_rmsd_is_not_replaced_by_separate_domain_fit(self):
        deposited, predicted, contacts, pae, rows = self.inputs()
        result = calculate_pose_metrics(deposited, predicted, contacts, pae, rows)
        self.assertAlmostEqual(result["rmsd"]["target_global_fit"]["target_ca_rmsd_angstrom"], 0.0, places=5)
        self.assertAlmostEqual(result["rmsd"]["a5_after_target_global_fit"]["variable_domain_ca_rmsd_angstrom"], 20.0, places=5)
        self.assertAlmostEqual(result["rmsd"]["a5_after_target_global_fit"]["interface_ca_rmsd_angstrom"], 20.0, places=5)
        self.assertAlmostEqual(result["rmsd"]["a5_separate_domain_fits"]["heavy_chain_ca_rmsd_angstrom"], 0.0, places=5)
        self.assertAlmostEqual(result["rmsd"]["a5_separate_domain_fits"]["light_chain_ca_rmsd_angstrom"], 0.0, places=5)

    def test_tag_proximity_does_not_count_as_variable_contact_recovery(self):
        deposited, predicted, contacts, pae, rows = self.inputs()
        result = calculate_pose_metrics(deposited, predicted, contacts, pae, rows)
        footprint = result["footprint"]
        self.assertEqual(footprint["full_construct"]["within_5_angstrom"], 1)
        self.assertEqual(footprint["purification_tags_after_light_domain"]["within_5_angstrom"], 1)
        self.assertEqual(footprint["a5_variable_domains"]["within_10_angstrom"], 0)
        self.assertTrue(footprint["tags_alone_meet_50_percent_rule_at_10_angstrom"])
        self.assertTrue(footprint["tag_and_full_construct_within_10_sets_identical"])
        self.assertEqual(result["contact_recovery"]["4.5"]["predicted_pairs_within_deposited_cutoff"], 0)
        self.assertEqual(result["contact_recovery"]["5.0"]["predicted_pairs_within_10_angstrom"], 0)

    def test_exact_a5_maps_and_residue_partition(self):
        deposited, predicted = self.models()
        mapping, variable, tags, other, ranges = map_a5_variable_domains(deposited, list(predicted["B"].get_residues()))
        self.assertEqual(ranges["H"]["predicted_b_start"], 2)
        self.assertEqual(ranges["H"]["predicted_b_end"], 4)
        self.assertEqual(ranges["L"]["predicted_b_start"], 7)
        self.assertEqual(ranges["L"]["predicted_b_end"], 9)
        self.assertEqual(variable, {1, 2, 3, 6, 7, 8})
        self.assertEqual(tags, {9})
        self.assertEqual(other, {0, 4, 5})
        self.assertEqual(mapping["H", "2", ""][0], 2)

    def test_nonunique_a5_sequence_map_fails_closed(self):
        deposited, predicted = self.models()
        predicted["B"][5].resname = "GLN"
        predicted["B"][6].resname = "VAL"
        predicted["B"][7].resname = "LEU"
        with self.assertRaisesRegex(RealIntegrationError, "not unique"):
            map_a5_variable_domains(deposited, list(predicted["B"].get_residues()))

    def test_target_identity_mismatch_fails_closed(self):
        deposited, predicted, contacts, pae, rows = self.inputs()
        predicted["A"][2].resname = "THR"
        with self.assertRaisesRegex(RealIntegrationError, "residue identity mismatch"):
            calculate_pose_metrics(deposited, predicted, contacts, pae, rows)


if __name__ == "__main__":
    unittest.main()
