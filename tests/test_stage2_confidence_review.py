import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from stage1.util import write_json
from stage2.confidence_review import inspect_case
from stage2.source_documents import RealIntegrationError, SourceDocuments


IPSAE_COLUMNS = "Chn1 Chn2 PAE Dist Type ipSAE ipSAE_d0chn ipSAE_d0dom ipTM_af ipTM_d0chn pDockQ pDockQ2 LIS n0res n0chn n0dom d0res d0chn d0dom nres1 nres2 dist1 dist2 Model".split()


class ConfidenceReviewTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.run_dir = self.root / "gc"
        self.run_dir.mkdir()

    def tearDown(self):
        self.temporary.cleanup()

    def build_case(self, fasta_b="S", interchain_pae=20.0, ipsae=0.0):
        prefix = "a5_control"
        fasta = ">protein|name=A\nAG\n>protein|name=B\n" + fasta_b + "\n"
        pdb = "\n".join([
            "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C",
            "ATOM      2  CA  GLY A   2       3.800   0.000   0.000  1.00 20.00           C",
            "TER",
            "ATOM      3  CA  SER B   1       4.000   0.000   0.000  1.00 20.00           C",
            "END",
        ]) + "\n"
        pae = np.full((3, 3), 0.25)
        pae[:2, 2:] = interchain_pae
        pae[2:, :2] = interchain_pae
        scores = {"pae": pae.tolist(), "plddt": [0.8, 0.7, 0.6]}
        d0 = max(1.0, 1.24 * (27.0 - 15.0) ** (1 / 3) - 1.8)
        calculated = []
        for matrix in (pae[:2, 2:], pae[2:, :2]):
            calculated.append(float((1 / (1 + (matrix / d0) ** 2)).mean(axis=1).max()))
        lines = [" ".join(IPSAE_COLUMNS)]
        for (chain1, chain2, row_type), iptm in zip((("A", "B", "asym"), ("B", "A", "asym"), ("A", "B", "max")), (calculated[0], calculated[1], calculated[0])):
            values = {name: "0" for name in IPSAE_COLUMNS}
            values.update({
                "Chn1": chain1,
                "Chn2": chain2,
                "PAE": "10",
                "Dist": "10",
                "Type": row_type,
                "ipSAE": f"{ipsae:.6f}",
                "ipSAE_d0chn": f"{ipsae:.6f}",
                "ipSAE_d0dom": f"{ipsae:.6f}",
                "ipTM_af": "0.100",
                "ipTM_d0chn": f"{iptm:.6f}",
                "n0chn": "3",
                "d0res": "1.000",
                "d0chn": "1.000",
                "d0dom": "1.000",
                "Model": "pred.model_idx_1",
            })
            lines.append(" ".join(values[name] for name in IPSAE_COLUMNS))
        members = {
            "input.fasta": fasta.encode(),
            "pred.model_idx_1.pdb": pdb.encode(),
            "scores.model_idx_1.json": json.dumps(scores).encode(),
            "pred.model_idx_1_ipsae.txt": ("\n".join(lines) + "\n").encode(),
        }
        archive = self.run_dir / (prefix + "_results.zip")
        with ZipFile(archive, "w") as output:
            for name, payload in members.items():
                output.writestr(name, payload)
        inventory = {
            "archive_path": "gc/" + archive.name,
            "archive_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
            "files": [
                {"name": name, "bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()}
                for name, payload in members.items()
            ],
        }
        live = {
            "live_submitted": True,
            "cap_status": "within_cap",
            "request_digest": "1" * 64,
            "terminal_job": {"JobName": "a5-job", "JobStatus": "Complete"},
            "normalized_settings_redacted": {
                "sequence": "AG:" + fasta_b,
                "pae_cutoff": 10,
                "dist_cutoff": 10,
                "useMSA": False,
                "numSeeds": 1,
                "numSamples": 1,
                "seed": 1,
                "numRecycles": 3,
                "inputFormat": "sequence",
            },
            "output_inventory": inventory,
        }
        write_json(self.run_dir / (prefix + "_live_record.json"), live)
        return live

    def inspect(self):
        return inspect_case(SourceDocuments(self.root), "gc", "a5_control")

    def test_zero_is_explained_by_high_pae_with_aligned_inputs(self):
        self.build_case()
        result = self.inspect()
        self.assertEqual(result["status"], "zero_ipsae_explained_by_high_interchain_pae")
        self.assertTrue(result["archive_and_member_digests_verified"])
        self.assertTrue(result["fasta_pdb_normalized_sequences_exact"])
        self.assertTrue(result["pae_matrix_and_plddt_chain_boundaries_exact"])
        self.assertTrue(result["independent_iptm_orientation_check"]["matches_to_1e-6"])
        self.assertEqual(result["interchain_pae"]["A_to_B"]["pairs_below_cutoff"], 0)
        self.assertEqual(result["physical_contacts"]["heavy_atom"]["residue_pair_count"], 2)
        self.assertEqual(result["physical_contacts"]["heavy_atom"]["minimum_symmetric_pae_angstrom"], 20.0)

    def test_zero_contradicting_low_pae_is_not_called_explained(self):
        self.build_case(interchain_pae=5.0)
        result = self.inspect()
        self.assertEqual(result["status"], "zero_ipsae_not_explained_by_pae_threshold")
        self.assertFalse(result["raw_ipsae_consistency"]["zero_explained_by_pae_threshold"])
        self.assertGreater(result["interchain_pae"]["A_to_B"]["pairs_below_cutoff"], 0)

    def test_nonzero_score_is_not_mislabeled_as_zero(self):
        self.build_case(ipsae=0.2)
        result = self.inspect()
        self.assertEqual(result["status"], "nonzero_ipsae_observed")
        self.assertFalse(result["raw_ipsae_consistency"]["all_reported_ipsae_variants_zero"])

    def test_sequence_mismatch_fails_closed(self):
        self.build_case(fasta_b="T")
        with self.assertRaisesRegex(RealIntegrationError, "FASTA/PDB sequence mismatch"):
            self.inspect()

    def test_member_digest_mismatch_fails_closed(self):
        live = self.build_case()
        live["output_inventory"]["files"][0]["sha256"] = "0" * 64
        write_json(self.run_dir / "a5_control_live_record.json", live)
        with self.assertRaisesRegex(RealIntegrationError, "Archive member digest mismatch"):
            self.inspect()

    def test_archive_digest_mismatch_fails_closed(self):
        self.build_case()
        with ZipFile(self.run_dir / "a5_control_results.zip", "a") as archive:
            archive.writestr("extra.txt", "changed")
        with self.assertRaisesRegex(RealIntegrationError, "Archive digest mismatch"):
            self.inspect()


if __name__ == "__main__":
    unittest.main()
