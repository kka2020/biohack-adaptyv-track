import json
import tempfile
import unittest
from pathlib import Path

from stage1.util import read_json, sha256_file
from stage3.pilot import A5_POSITIONS, A5_SITE_ID, build_target_sites, draft_requests


ROOT = Path(__file__).resolve().parents[1]
TARGET_CONFIG = ROOT / "artifacts/stage1/audit-e293c149206e3e48/target_hackathon/target_config.json"
CONTACTS = ROOT / "artifacts/stage1/audit-e293c149206e3e48/structure_release/a5_contacts.json"
POLICY = ROOT / "config/stage3_pilot_policy.json"
MSA_DRAFT = ROOT / "artifacts/stage2/a5-msa-control/request_draft.json"


class Stage3PilotTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.output = Path(self.temporary.name) / "target_sites.json"

    def tearDown(self):
        self.temporary.cleanup()

    def build(self):
        return build_target_sites(ROOT, TARGET_CONFIG, CONTACTS, POLICY, self.output)

    def test_target_selection_reproduces_verified_two_site_contract(self):
        result = self.build()
        self.assertEqual(result["status"], "provisional_two_site_pilot_targets_verified")
        self.assertEqual(result["sites"]["3D8"]["hotspots"], [234, 235, 237])
        self.assertEqual(result["sites"][A5_SITE_ID]["hotspots"], list(A5_POSITIONS))
        self.assertEqual(result["target"]["sha256"], "fa02036018aab98515dccf313ce8476b2092621b999e6d0bc7fcbfdab0ab40e6")
        self.assertEqual(result["sites"][A5_SITE_ID]["binding_site"]["A"], "85 86 94 95 97 100")
        self.assertTrue(result["source_unchanged"])
        self.assertEqual(read_json(self.output), result)

    def test_a5_residues_pass_exposure_coordinates_glycan_and_connectivity(self):
        result = self.build()
        site = result["sites"][A5_SITE_ID]
        self.assertEqual(len(site["residue_identities"]), 6)
        for residue in site["residue_identities"]:
            self.assertTrue(residue["observed_coordinates"])
            self.assertTrue(residue["backbone_ordered"])
            self.assertTrue(residue["fully_modeled"])
            self.assertGreaterEqual(min(residue["car_100_400_960"]), 0.2)
            self.assertGreater(residue["nearest_deposited_glycan_distance_angstrom"], 4.5)
        selected = set(A5_POSITIONS)
        parent = {position: position for position in selected}

        def find(position):
            if parent[position] != position:
                parent[position] = find(parent[position])
            return parent[position]

        for edge in site["connecting_edges"]:
            left, right = edge["gc_positions"]
            parent[find(left)] = find(right)
        self.assertEqual(len({find(position) for position in selected}), 1)

    def test_request_matrix_is_bounded_and_submission_is_not_authorized(self):
        target_sites = self.build()
        cases = draft_requests(target_sites, read_json(MSA_DRAFT))
        self.assertEqual(len(cases), 5)
        boltzgen = [case for case in cases if case["type"] == "boltzgen"]
        self.assertEqual(len(boltzgen), 4)
        self.assertEqual(sum(case["settings"]["numDesigns"] for case in boltzgen), 20)
        self.assertEqual(sum(case["settings"]["budget"] for case in boltzgen), 8)
        self.assertEqual({case["modality"] for case in boltzgen}, {"protein", "nanobody"})
        self.assertEqual({case["site_id"] for case in boltzgen}, {"3D8", A5_SITE_ID})
        for case in cases:
            self.assertEqual(case["cap"]["value"], 1)
            self.assertNotIn("approved", case)
            self.assertNotIn("live_submitted", case)
        for case in boltzgen:
            self.assertTrue(case["settings"]["filterBindingSite"])
            self.assertFalse(case["settings"]["skipRefolding"])
            self.assertTrue(case["settings"]["saveIntermediates"])
            self.assertEqual(case["settings"]["omitAAs"], "C")
        protein = [case for case in boltzgen if case["modality"] == "protein"]
        self.assertTrue(all(case["settings"]["lengthRange"] == "90,120" for case in protein))
        control = next(case for case in cases if case["type"] == "chai")
        self.assertTrue(control["settings"]["useMSA"])
        self.assertEqual(control["settings"]["numSeeds"], 1)
        self.assertEqual(control["settings"]["numSamples"], 1)

    def test_policy_is_digest_bound_successor_with_strict_recommendation_gates(self):
        policy = read_json(POLICY)
        self.assertEqual(policy["status"], "frozen")
        self.assertTrue(policy["origin"]["pre_registered_before_stage3_candidate_results"])
        previous = policy["supersedes"]
        self.assertEqual(sha256_file(ROOT / previous["path"]), previous["sha256"])
        self.assertEqual(policy["scope"]["provider_job_cap"], 5)
        self.assertEqual(policy["scope"]["raw_design_cap"], 20)
        self.assertEqual(policy["scope"]["final_boltzgen_budget_cap"], 8)
        self.assertFalse(policy["scope"]["expansion_authorized"])
        self.assertEqual(policy["pilot_shortlist_gates"]["design_ptm_minimum"], 0.75)
        self.assertEqual(policy["pilot_shortlist_gates"]["filter_rmsd_maximum_angstrom"], 2.5)
        self.assertTrue(policy["submission_recommendation_gates"]["confirmation"]["second_model_or_second_seed_required"])
        self.assertFalse(policy["submission_recommendation_gates"]["experimental_validation_required_for_computational_export"])
        self.assertEqual(policy["ranking"]["submission_cap"], 5)
        self.assertLess(policy["ranking"]["maximum_sequences_per_backbone_group"], 3)

    def test_validated_package_has_exact_caps_and_no_submission(self):
        package = read_json(ROOT / "artifacts/stage3/pilot-preflight/pilot_package.json")
        self.assertTrue(package["approval_ready"])
        self.assertFalse(package["approved"])
        self.assertFalse(package["live_submitted"])
        self.assertEqual(package["provider_compute_jobs_created"], 0)
        self.assertEqual(package["submission_attempts"], 0)
        self.assertEqual(len(package["cases"]), 5)
        self.assertEqual(package["total_cap"]["requested_provider_jobs"], 5)
        self.assertEqual(package["total_cap"]["raw_designs"], 20)
        self.assertEqual(package["total_cap"]["final_boltzgen_designs"], 8)
        for case in package["cases"]:
            self.assertTrue(case["job_name_absent_before_validation"])
            self.assertTrue(case["validation"]["valid"])
            self.assertEqual(case["requested_provider_jobs"], 1)
            self.assertFalse(case["approved"])
            self.assertFalse(case["live_submitted"])
            self.assertEqual(len(case["normalized_request_digest"]), 64)

    def test_strategy_provenance_and_documentation_digests_resolve(self):
        provenance = read_json(ROOT / "artifacts/stage3/strategy_provenance.json")
        living_documents = {"AGENTS.md", "ROADMAP_STAGE3.md", "TEAMMATE_HANDOFF.md"}
        for path, digest in provenance["source_digests"].items():
            if path not in living_documents:
                self.assertEqual(sha256_file(ROOT / path), digest, path)
        for document in provenance["documentation"]:
            path = document["path"]
            self.assertTrue((ROOT / path).is_file())
            self.assertEqual(len(document["sha256"]), 64)
            if path not in living_documents:
                self.assertEqual(sha256_file(ROOT / path), document["sha256"])
        package = read_json(ROOT / "artifacts/stage3/pilot-preflight/pilot_package.json")
        self.assertEqual(provenance["pilot_package"]["package_normalized_digest"], package["package_normalized_digest"])
        self.assertTrue(provenance["live_submitted"])
        self.assertEqual(provenance["provider_compute_jobs_created"], 15)
        self.assertEqual(provenance["execution"]["accepted_provider_job_rows_created"], 6)
        self.assertEqual(provenance["execution"]["submission_attempts"], 12)
        self.assertEqual(provenance["execution"]["automatic_retries"], 0)
        self.assertEqual(provenance["execution"]["original_package"]["pre_creation_rejections"], 4)
        for path in ["AGENTS.md", "ROADMAP_STAGE3.md", "TEAMMATE_HANDOFF.md"]:
            text = (ROOT / path).read_text()
            self.assertIn("stage3", text.lower())
            self.assertIn(package["package_normalized_digest"], text)


if __name__ == "__main__":
    unittest.main()
