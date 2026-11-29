import copy
import csv
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from stage1.provider.client import ProviderHTTPError, ProviderResponse
from stage1.util import canonical_digest, read_json, sha256_file, write_json
from stage2.source_documents import RealIntegrationError
from stage3.fixed_target_control import (
    _assert_case,
    _assert_normalized,
    prepare_control,
    validate_preflight,
)


ROOT = Path(__file__).resolve().parents[1]
POLICY = "config/stage3_fixed_target_control_policy.json"
INPUTS = [
    "config/stage3_fixed_target_control_policy.json",
    "artifacts/stage3/offline-reset/target_reset.json",
    "artifacts/stage3/offline-reset/fixed_target_control_plan.json",
    "artifacts/stage3/offline-reset/target_5LJY_gc_disulfide_aware.pdb",
    "artifacts/stage3/a5-reference-reset/a5_construct_candidates.json",
    "artifacts/stage3/a5-reference-reset/contact_map.json",
    "artifacts/stage2/a5-pose-review/pose_review.json",
    "data/snapshots/5LJY/27fb2599c3cf2959e180b9ebcb727a06a69c6de84e74b6936f06c2aff5ee62c9-5LJY.cif",
]


class FakeClient:
    def __init__(self, registered=False, existing=False, verdict=None):
        self.registered = registered
        self.existing = existing
        self.verdict = verdict
        self.calls = []
        self.validation_calls = 0

    def request(self, method, path, query=None, payload=None, **kwargs):
        self.calls.append((method, path))
        if path == "/tools/boltz/schema":
            return ProviderResponse(200, b'{"properties": {}}', {})
        if path == "/usage-statistics":
            return ProviderResponse(200, b'{"users": []}', {})
        if path == "/files":
            body = json.dumps(["account/target_5LJY_gc_disulfide_aware.pdb"] if self.registered else []).encode()
            return ProviderResponse(200, body, {})
        if path == "/validate-job":
            self.validation_calls += 1
            if self.verdict is not None:
                return ProviderResponse(200, json.dumps(self.verdict).encode(), {})
            normalized = dict(payload["settings"])
            normalized["providerDefault"] = "preserved"
            return ProviderResponse(200, json.dumps({"valid": True, "normalized": normalized, "quota": {"requested": 1}}).encode(), {})
        raise AssertionError((method, path))

    def get_job(self, job_name):
        if self.existing:
            return {"JobName": job_name, "JobStatus": "Stopped"}
        raise ProviderHTTPError("GET", "/jobs", 400, {"detail": "Job not found"})


class FixedTargetControlTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "root"
        self.root.mkdir()
        for relative in INPUTS:
            destination = self.root / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / relative, destination)
        self.output = Path(self.temporary.name) / "preflight"

    def tearDown(self):
        self.temporary.cleanup()

    def prepare(self):
        return prepare_control(self.root)

    def test_request_and_residue_map_have_exact_constructs(self):
        prepared = self.prepare()
        settings = prepared["case"]["settings"]
        self.assertEqual(list(map(len, settings["sequence"].split(":"))), [374, 242])
        self.assertEqual(settings["templateFiles"], ["target_5LJY_gc_disulfide_aware.pdb"])
        self.assertEqual(settings["templateMapping"], [{
            "template_name": "target_5LJY_gc_disulfide_aware.pdb",
            "mappings": [{"boltzChainID": "A", "templateChainID": "A"}],
        }])
        self.assertEqual(settings["numSeeds"], 1)
        self.assertEqual(settings["numSamples"], 1)
        self.assertNotIn("numDesigns", settings)
        self.assertNotIn("binderType", settings)
        self.assertNotIn("WSHPQFEK", settings["sequence"].split(":")[1])
        rows = prepared["rows"]
        self.assertEqual(len(rows), 616)
        self.assertEqual(rows[0]["author_seq_id"], 15)
        self.assertEqual(rows[373]["author_seq_id"], 414)
        self.assertEqual(rows[374]["predicted_chain"], "B")
        self.assertEqual(rows[380]["deposited_chain"], "H")
        self.assertEqual(rows[509]["deposited_chain"], "L")
        self.assertEqual(sum(row["construct_role"].endswith("variable_domain") for row in rows), 220)
        self.assertFalse(any(row["construct_role"] == "purification_or_cloning_tag" for row in rows))

    def test_altered_target_and_a5_bytes_fail_before_provider_use(self):
        target = self.root / "artifacts/stage3/offline-reset/target_5LJY_gc_disulfide_aware.pdb"
        with target.open("a", encoding="ascii") as handle:
            handle.write("\n")
        with self.assertRaisesRegex(RuntimeError, "digest mismatch"):
            self.prepare()
        shutil.copy2(ROOT / "artifacts/stage3/offline-reset/target_5LJY_gc_disulfide_aware.pdb", target)
        a5_path = self.root / "artifacts/stage3/a5-reference-reset/a5_construct_candidates.json"
        document = read_json(a5_path)
        document["candidates"][0]["sequence"] = "A" + document["candidates"][0]["sequence"][1:]
        a5_path.write_text(json.dumps(document), encoding="utf-8")
        with self.assertRaisesRegex(RuntimeError, "A5 reference digest mismatch"):
            self.prepare()

    def test_wrong_sequence_and_extra_template_mapping_fail(self):
        prepared = self.prepare()
        case = copy.deepcopy(prepared["case"])
        case["settings"]["sequence"] = "A" * 457 + ":" + case["settings"]["sequence"].split(":")[1]
        with self.assertRaisesRegex(RuntimeError, "374-residue"):
            _assert_case(case, prepared["policy"])
        normalized = copy.deepcopy(prepared["case"]["settings"])
        normalized["templateMapping"] = [{
            "template_name": "target_5LJY_gc_disulfide_aware.pdb",
            "mappings": [{"boltzChainID": "A", "templateChainID": "A"}, {"boltzChainID": "B", "templateChainID": "B"}],
        }]
        with self.assertRaisesRegex(RuntimeError, "Normalized control changed field: templateMapping"):
            _assert_normalized(prepared["case"], normalized)

    def test_mock_validation_never_uploads_or_submits(self):
        client = FakeClient()
        package = validate_preflight(self.root, self.output, client=client)
        self.assertEqual(package["status"], "validated_pending_explicit_user_approval")
        self.assertTrue(package["approval_ready"])
        self.assertTrue(package["upload_required"])
        self.assertFalse(package["approved"])
        self.assertFalse(package["live_submitted"])
        self.assertEqual(package["provider_compute_jobs_created"], 0)
        self.assertEqual(package["total_cap"]["value"], 1)
        self.assertEqual(package["total_cap"]["raw_designs"], 0)
        self.assertEqual(package["total_cap"]["retries"], 0)
        self.assertFalse(any(path.startswith(("/upload", "/submit-job", "/submit-batch")) for _, path in client.calls))
        self.assertEqual(client.validation_calls, 1)
        case = package["cases"][0]
        self.assertEqual(case["normalized_settings_redacted"]["providerDefault"], "preserved")
        expected = canonical_digest({"type": case["type"], "settings": case["normalized_settings_redacted"]})
        self.assertEqual(case["normalized_request_digest"], expected)
        with (self.output / "control_residue_map.tsv").open(newline="") as handle:
            self.assertEqual(len(list(csv.DictReader(handle, delimiter="\t"))), 616)

    def test_registered_file_does_not_require_upload_and_digest_is_reproducible(self):
        first = validate_preflight(self.root, self.output, client=FakeClient(registered=True))
        second = validate_preflight(self.root, Path(self.temporary.name) / "second", client=FakeClient(registered=True))
        self.assertFalse(first["upload_required"])
        self.assertEqual(first["package_normalized_digest"], second["package_normalized_digest"])
        self.assertEqual(first["cases"][0]["normalized_request_digest"], second["cases"][0]["normalized_request_digest"])

    def test_approved_upload_record_is_linked_to_validated_package(self):
        write_json(self.output / "upload.json", {
            "upload_called": True,
            "registered": True,
            "sha256": "2201c133e74a86bd17785ad486c775381d1915d7a78297f77562bfa6b78043a0",
        })
        package = validate_preflight(self.root, self.output, client=FakeClient(registered=True))
        self.assertTrue(package["upload_performed"])
        self.assertEqual(package["upload_record"]["sha256"], sha256_file(self.output / "upload.json"))
        self.assertEqual(package["status"], "validated_pending_explicit_user_approval")
        self.assertEqual(package["provider_compute_jobs_created"], 0)

    def test_registration_requirement_and_job_collision_fail_closed(self):
        client = FakeClient(verdict={"valid": False, "error": "templateFiles not found; upload required"})
        package = validate_preflight(self.root, self.output, client=client)
        self.assertEqual(package["status"], "not_ready_requires_explicit_upload_approval")
        self.assertFalse(package["approval_ready"])
        self.assertFalse(any(path.startswith(("/upload", "/submit-job", "/submit-batch")) for _, path in client.calls))
        collision = FakeClient(existing=True)
        with self.assertRaisesRegex(RealIntegrationError, "already exists"):
            validate_preflight(self.root, Path(self.temporary.name) / "collision", client=collision)
        self.assertEqual(collision.validation_calls, 0)
        self.assertFalse(any(path.startswith(("/upload", "/submit-job", "/submit-batch")) for _, path in collision.calls))

    def test_recorded_upload_boundary_and_normalized_package(self):
        previous = read_json(ROOT / "artifacts/stage3/fixed-target-preflight/pre-upload/status.json")
        previous_validation = read_json(ROOT / "artifacts/stage3/fixed-target-preflight/pre-upload/validation.json")
        self.assertEqual(previous["status"], "not_ready_requires_explicit_upload_approval")
        self.assertIsNone(previous["normalized_request_digest"])
        self.assertEqual(previous_validation["validation"]["errors"][0]["rule"], "file_not_uploaded")
        package = read_json(ROOT / "artifacts/stage3/fixed-target-preflight/preflight_package.json")
        validation = read_json(ROOT / "artifacts/stage3/fixed-target-preflight/validation.json")
        self.assertEqual(package["status"], "validated_pending_explicit_user_approval")
        self.assertTrue(package["approval_ready"])
        self.assertFalse(package["upload_required"])
        self.assertTrue(package["upload_performed"])
        self.assertEqual(package["provider_compute_jobs_created"], 0)
        self.assertEqual(package["cases"][0]["normalized_request_digest"], "87ccd117240fc19ccb2461d350ccbd7e94710047cb2d6c57a6a6e2f08877d132")
        self.assertTrue(validation["validation"]["valid"])
        self.assertFalse(validation["upload_called"])
        self.assertFalse(validation["submission_called"])
        self.assertEqual(sha256_file(ROOT / package["residue_map"]["path"]), package["residue_map"]["sha256"])

    def test_rejection_correction_removes_only_invalid_default(self):
        package = read_json(ROOT / "artifacts/stage3/fixed-target-correction-1/correction_package.json")
        case = package["cases"][0]
        self.assertEqual(package["status"], "corrected_pending_explicit_user_approval")
        self.assertFalse(package["approved"])
        self.assertEqual(package["provider_compute_jobs_created"], 0)
        self.assertEqual(case["correction"]["removed_field"], "predictProteinAffinity")
        self.assertEqual(case["correction"]["previous_normalized_request_digest"], "87ccd117240fc19ccb2461d350ccbd7e94710047cb2d6c57a6a6e2f08877d132")
        self.assertNotIn("predictProteinAffinity", case["normalized_settings_redacted"])
        self.assertEqual(case["normalized_request_digest"], "b949e7d638b817acb1957837a2286d0e0b501936b43cf29021d1e03bb12ee021")
        self.assertEqual(case["correction"]["digest_reconciliation"]["previous_redacted_request_digest"], "9aa77004a6426a5eebf0683b18e18bc218c2dcc71997dab647f1d215dd52e3c5")
        self.assertEqual(package["original_submission_attempts"], 1)
        self.assertEqual(package["automatic_retries"], 0)

    def test_policy_supersedes_and_historical_sources_are_unchanged(self):
        old_policy = ROOT / "config/stage3_pilot_policy.json"
        reset = ROOT / "artifacts/stage3/offline-reset/target_reset.json"
        old_digests = (sha256_file(old_policy), sha256_file(reset))
        policy = read_json(ROOT / POLICY)
        self.assertEqual(sha256_file(ROOT / policy["supersedes"]["path"]), policy["supersedes"]["sha256"])
        self.assertTrue(policy["scope"]["control_only"])
        self.assertFalse(policy["scope"]["generation_authorized"])
        self.assertEqual(policy["pose_review"]["minimum_hotspots_with_variable_domain_contact_within_5_angstrom"], 4)
        prepare_control(ROOT)
        self.assertEqual((sha256_file(old_policy), sha256_file(reset)), old_digests)


if __name__ == "__main__":
    unittest.main()
