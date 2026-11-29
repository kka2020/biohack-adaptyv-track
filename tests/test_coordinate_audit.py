import shutil
import tempfile
import unittest
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from stage1.coordinate_audit import compare_coordinate_sequences, run_coordinate_audit
from stage1.manifest import verify_sources
from stage1.util import Stage1Error, sha256_file


FIXTURE = Path(__file__).parent / "fixtures" / "offset_insertion.cif"


class CoordinateAuditTests(unittest.TestCase):
    def test_fixture_coordinate_identities_match_deposited_sequence(self):
        chains = compare_coordinate_sequences(MMCIF2Dict(str(FIXTURE)))

        self.assertEqual(len(chains), 1)
        self.assertEqual(chains[0]["coordinate_residue_count"], 6)
        self.assertEqual(chains[0]["coordinate_derived_sequence_one_letter"], "ACVDWG")
        self.assertEqual(chains[0]["mismatch_count"], 0)

    def test_coordinate_substitution_is_reported_not_hidden(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "mismatch.cif"
            path.write_text(FIXTURE.read_text().replace("ATOM 1 N N ALA", "ATOM 1 N N GLY"))
            chains = compare_coordinate_sequences(MMCIF2Dict(str(path)))

        self.assertEqual(chains[0]["status"], "fail")
        self.assertTrue(
            any(
                mismatch["field"] == "label_comp_id" and mismatch["expected"] == "ALA" and "GLY" in mismatch["observed"]
                for mismatch in chains[0]["mismatches"]
            )
        )
        self.assertIn("GLY", chains[0]["coordinate_derived_sequence_mon_ids"])
        self.assertEqual(chains[0]["coordinate_derived_sequence_one_letter"], "XCVDWG")

    def test_real_records_have_no_coordinate_sequence_mismatch(self):
        root = Path(__file__).parents[1]
        audit_dir = root / "artifacts" / "stage1" / "audit-e293c149206e3e48"
        artifact = audit_dir / "coordinate_sequence_audit.json"
        before = sha256_file(artifact) if artifact.exists() else None
        try:
            verify_sources(root, ["5LJY", "5LJZ"])
            with tempfile.TemporaryDirectory() as temporary:
                temporary_audit = Path(temporary)
                shutil.copy(audit_dir / "target_audit.json", temporary_audit / "target_audit.json")
                result, _ = run_coordinate_audit(root, temporary_audit)
        except Stage1Error as error:
            raise unittest.SkipTest(str(error))

        self.assertEqual(result["status"], "pass")
        self.assertEqual(result["mismatch_count"], 0)
        counts = {structure["pdb_id"]: structure["chains"][0]["coordinate_residue_count"] for structure in result["structures"]}
        self.assertEqual(counts, {"5LJY": 374, "5LJZ": 410})
        self.assertEqual(sha256_file(artifact), before)


if __name__ == "__main__":
    unittest.main()
