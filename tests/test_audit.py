import unittest
from pathlib import Path

from stage1.mmcif_audit import Reference, audit_structure, validate_coordinate_identifiers
from stage1.util import Stage1Error


FIXTURE = Path(__file__).parent / "fixtures" / "offset_insertion.cif"
REFERENCE = Reference("FIXTURE", 1, 6, "ACDEFG", "ACDEFG", ">fixture")


class AuditFixtureTests(unittest.TestCase):
    def setUp(self):
        self.audit, self.rows, self.coordinates = audit_structure(FIXTURE, "FIXTURE", REFERENCE)

    def test_fixture_covers_every_reference_position(self):
        self.assertEqual(self.audit["errors"], [])
        self.assertEqual(len(self.rows), 6)
        self.assertEqual([row["gc_position"] for row in self.rows], [1, 2, 3, 4, 5, 6])
        self.assertEqual(self.audit["gc_chains"][0]["reference_position_count"], 6)

    def test_author_offset_and_archive_ids_remain_distinct(self):
        self.assertEqual(self.rows[0]["label_asym_id"], "A")
        self.assertEqual(self.rows[0]["auth_asym_id"], "X")
        self.assertEqual(self.rows[0]["label_seq_id"], "1")
        self.assertEqual(self.rows[0]["auth_seq_id"], "101")

    def test_insertion_code_and_construct_insertion_are_separate(self):
        insertions = self.audit["gc_chains"][0]["construct_only_insertions"]

        self.assertEqual(len(insertions), 1)
        self.assertEqual(insertions[0]["deposited_residue"], "V")
        self.assertEqual(insertions[0]["auth_seq_id"], "103")
        self.assertEqual(insertions[0]["insertion_code"], "A")
        self.assertNotIn("103", {row["auth_seq_id"] for row in self.rows})

    def test_substitution_and_coordinate_gap_are_different(self):
        gap = next(row for row in self.rows if row["gc_position"] == 4)
        substitution = next(row for row in self.rows if row["gc_position"] == 5)

        self.assertEqual(gap["coordinate_status"], "deposited_without_coordinates")
        self.assertEqual(gap["deposited_residue"], "E")
        self.assertEqual(gap["discrepancy"], "")
        self.assertEqual(substitution["coordinate_status"], "observed")
        self.assertEqual(substitution["expected_residue"], "F")
        self.assertEqual(substitution["deposited_residue"], "W")
        self.assertEqual(substitution["discrepancy"], "substitution")

    def test_coordinate_identifiers_round_trip(self):
        validation = validate_coordinate_identifiers(self.rows, {"FIXTURE": self.coordinates})
        self.assertEqual(validation["observed_coordinate_identifiers_checked"], 5)

    def test_invalid_coordinate_claim_is_rejected(self):
        rows = [dict(row) for row in self.rows]
        rows[0]["coordinate_status"] = "deposited_without_coordinates"

        with self.assertRaisesRegex(Stage1Error, "marked missing"):
            validate_coordinate_identifiers(rows, {"FIXTURE": self.coordinates})


if __name__ == "__main__":
    unittest.main()
