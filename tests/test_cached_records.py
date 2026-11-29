import unittest
from pathlib import Path

from stage1.manifest import verify_sources
from stage1.mmcif_audit import load_reference, audit_structure, validate_coordinate_identifiers
from stage1.util import Stage1Error, read_json


class CachedRecordTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = Path(__file__).parents[1]
        try:
            cls.sources = verify_sources(cls.root, ["P08668", "5LJY", "5LJZ"])
        except Stage1Error as error:
            raise unittest.SkipTest(f"Real source cache is not populated: {error}")
        cls.config = read_json(cls.root / "config" / "sources.json")
        cls.reference = load_reference(cls.sources["P08668"].path, cls.config)

    def test_real_chains_account_for_all_457_positions(self):
        expected = {"5LJY": 1, "5LJZ": 1}
        for pdb_id, chain_count in expected.items():
            with self.subTest(pdb_id=pdb_id):
                audit, rows, coordinates = audit_structure(self.sources[pdb_id].path, pdb_id, self.reference)
                self.assertEqual(audit["errors"], [])
                self.assertEqual(len(audit["gc_chains"]), chain_count)
                self.assertEqual(len(rows), 457 * chain_count)
                self.assertEqual({row["gc_position"] for row in rows}, set(range(1, 458)))
                validation = validate_coordinate_identifiers(rows, {pdb_id: coordinates})
                self.assertEqual(validation["status"], "pass")
                self.assertEqual(
                    validation["observed_coordinate_identifiers_checked"],
                    sum(row["coordinate_status"] == "observed" for row in rows),
                )

    def test_real_sequence_discrepancies(self):
        audit_jy, _, _ = audit_structure(self.sources["5LJY"].path, "5LJY", self.reference)
        audit_jz, _, _ = audit_structure(self.sources["5LJZ"].path, "5LJZ", self.reference)

        self.assertEqual(audit_jy["gc_chains"][0]["sequence_discrepancies"], [])
        discrepancies = audit_jz["gc_chains"][0]["sequence_discrepancies"]
        substitutions = [row for row in discrepancies if row["type"] == "substitution"]
        self.assertEqual(len(substitutions), 1)
        self.assertEqual(substitutions[0]["gc_position"], 115)
        self.assertEqual(substitutions[0]["uniprot_position"], 763)
        self.assertEqual(substitutions[0]["expected_residue"], "W")
        self.assertEqual(substitutions[0]["deposited_residue"], "H")


if __name__ == "__main__":
    unittest.main()
