import shutil
import tempfile
import unittest
from pathlib import Path

from stage1.evidence import latest_directory, run_evidence
from stage1.util import Stage1Error


class CachedEvidenceTests(unittest.TestCase):
    def test_published_ranges_validate_against_reference_and_structures(self):
        root = Path(__file__).parents[1]
        try:
            audit_dir = latest_directory(root)
            with tempfile.TemporaryDirectory() as temporary:
                temporary_audit = Path(temporary)
                for filename in ("target_audit.json", "residue_map.tsv"):
                    shutil.copy(audit_dir / filename, temporary_audit / filename)
                evidence, _ = run_evidence(root, temporary_audit)
        except Stage1Error as error:
            raise unittest.SkipTest(f"Real audit/cache is not populated: {error}")

        self.assertEqual(evidence["status"], "recorded")
        self.assertEqual(evidence["site_review"]["status"], "open")
        claims = {claim["id"]: claim for claim in evidence["claims"]}
        peptide = claims["3D8_mapped_peptide"]["ranges"][0]
        strand = claims["3D8_i_strand"]["ranges"][0]
        self.assertEqual(peptide["reference_sequence_observed"], "GFLCPEFPGSFRKKC")
        self.assertEqual(len(peptide["structural_mappings"]), 30)
        self.assertEqual(strand["reference_sequence_observed"], "GSFRKKC")
        self.assertEqual(len(strand["structural_mappings"]), 14)
        glycan = claims["N280_glycosylation"]["positions"][0]
        self.assertEqual(glycan["reference_residue_observed"], "N")
        self.assertEqual(claims["N280_glycosylation"]["assay_occupancy"], "unknown")
        self.assertFalse(claims["3D8_mapped_peptide"]["observed_atomic_contact_map"])
        self.assertTrue(claims["A5_complex"]["observed_atomic_contact_map"])


if __name__ == "__main__":
    unittest.main()
