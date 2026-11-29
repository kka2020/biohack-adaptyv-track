import json
import tempfile
import unittest
from pathlib import Path

from stage1.provider.client import ProviderHTTPError, ProviderResponse, ProviderTransportError
from stage1.util import canonical_digest, write_json
from stage2.source_documents import RealIntegrationError
from stage3.live_pilot import _lookup_job_name, submit_approved_pilot


class FakeClient:
    def __init__(self, transport_failures=(), add_framework_default=False, add_filter_default=False, files=None):
        self.rows = {}
        self.transport_failures = set(transport_failures)
        self.add_framework_default = add_framework_default
        self.add_filter_default = add_filter_default
        self.files = ["target_5LJY_gc.pdb"] if files is None else files
        self.submitted = []

    def request(self, method, path, query=None, payload=None, **kwargs):
        if path == "/usage-statistics":
            return ProviderResponse(200, b'{"users": []}', {})
        if path == "/files":
            return ProviderResponse(200, json.dumps(self.files).encode(), {})
        if path == "/validate-job":
            normalized = dict(payload["settings"])
            if self.add_framework_default:
                normalized["frameworkInputType"] = "structure"
            if self.add_filter_default:
                normalized["pLDDT"] = 0.8
            body = json.dumps({"valid": True, "normalized": normalized, "quota": {"requested": 1}}).encode()
            return ProviderResponse(200, body, {})
        raise AssertionError((method, path))

    def get_job(self, job_name):
        if job_name in self.rows:
            return self.rows[job_name]
        raise ProviderHTTPError("GET", "/jobs", 400, {"detail": "Job " + job_name + " not found"})

    def submit_normalized(self, job_name, request, normalized_settings):
        self.submitted.append(job_name)
        self.rows[job_name] = {"JobName": job_name, "JobStatus": "Running"}
        if job_name in self.transport_failures:
            raise ProviderTransportError("simulated timeout")
        return job_name


class LivePilotTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        cases = []
        for index in range(5):
            settings = {"binderType": "protein", "targetFile": "target_5LJY_gc.pdb", "numDesigns": 5, "case": index}
            cases.append({
                "case_id": "case_" + str(index),
                "type": "boltzgen",
                "job_name": "job-" + str(index),
                "site_id": "3D8",
                "settings": settings,
                "input_sha256": "a" * 64,
                "normalized_request_digest": canonical_digest({"type": "boltzgen", "settings": settings}),
                "cap": {"units": "provider_jobs", "value": 1},
            })
        self.package = {
            "package_id": "STAGE3-BOLTZGEN-PILOT-001",
            "package_normalized_digest": "package-digest",
            "approval_ready": True,
            "live_submitted": False,
            "total_cap": {"units": "provider_jobs", "value": 5},
            "cases": cases,
        }
        write_json(self.root / "package.json", self.package)

    def tearDown(self):
        self.temporary.cleanup()

    def test_all_five_submit_once_after_revalidation(self):
        client = FakeClient()
        result = submit_approved_pilot(self.root, "package.json", self.root / "live", client=client)
        self.assertEqual(client.submitted, ["job-" + str(index) for index in range(5)])
        self.assertEqual(result["submission_attempts"], 5)
        self.assertEqual(result["automatic_retries"], 0)
        self.assertEqual(result["provider_compute_jobs_created"], 5)
        approval = json.loads((self.root / "live/approval.json").read_text())
        self.assertTrue(approval["approved"])
        self.assertTrue(approval["live_submitted"])
        for case in self.package["cases"]:
            record = json.loads((self.root / "live/cases" / case["case_id"] / "live_record.json").read_text())
            self.assertEqual(record["submission"]["status"], "submitted")
            self.assertEqual(record["request_digest"], case["normalized_request_digest"])

    def test_digest_mismatch_stops_before_any_submission(self):
        self.package["cases"][0]["normalized_request_digest"] = "0" * 64
        write_json(self.root / "package.json", self.package)
        client = FakeClient()
        with self.assertRaisesRegex(RealIntegrationError, "digest changed after approval"):
            submit_approved_pilot(self.root, "package.json", self.root / "live", client=client)
        self.assertEqual(client.submitted, [])
        self.assertFalse((self.root / "live/approval.json").exists())

    def test_transport_failure_reconciles_without_retry(self):
        client = FakeClient(transport_failures={"job-0"})
        result = submit_approved_pilot(self.root, "package.json", self.root / "live", client=client)
        self.assertEqual(client.submitted, ["job-" + str(index) for index in range(5)])
        record = json.loads((self.root / "live/cases/case_0/live_record.json").read_text())
        self.assertEqual(record["submission"]["status"], "reconciled")
        self.assertTrue(record["live_submitted"])
        self.assertEqual(record["submission"]["automatic_retries"], 0)
        self.assertEqual(result["submission_attempts"], 5)

    def test_normalized_default_correction_is_revalidated_before_submission(self):
        for case in self.package["cases"]:
            case["correction"] = {"removed_field": "frameworkInputType"}
        write_json(self.root / "package.json", self.package)
        client = FakeClient(add_framework_default=True)
        result = submit_approved_pilot(self.root, "package.json", self.root / "live", client=client, approval_evidence="Correction approved")
        self.assertEqual(result["submission_attempts"], 5)
        approval = json.loads((self.root / "live/approval.json").read_text())
        self.assertEqual(approval["approval_evidence"], "Correction approved")
        record = json.loads((self.root / "live/cases/case_0/live_record.json").read_text())
        self.assertNotIn("frameworkInputType", record["normalized_settings_redacted"])

    def test_multiple_normalized_defaults_are_removed_before_submission(self):
        for case in self.package["cases"]:
            case["correction"] = {"removed_fields": ["frameworkInputType", "pLDDT"]}
        write_json(self.root / "package.json", self.package)
        client = FakeClient(add_framework_default=True, add_filter_default=True)
        result = submit_approved_pilot(self.root, "package.json", self.root / "live", client=client)
        self.assertEqual(result["submission_attempts"], 5)
        record = json.loads((self.root / "live/cases/case_0/live_record.json").read_text())
        self.assertNotIn("frameworkInputType", record["normalized_settings_redacted"])
        self.assertNotIn("pLDDT", record["normalized_settings_redacted"])

    def fixed_target_package(self):
        settings = {"templateFiles": ["target_5LJY_gc_disulfide_aware.pdb"], "numSeeds": 1, "numSamples": 1}
        package = {
            "package_id": "FIXED-TARGET-TEST",
            "package_normalized_digest": "fixed-package-digest",
            "approval_ready": True,
            "live_submitted": False,
            "target": {"registered_name": "target_5LJY_gc_disulfide_aware.pdb"},
            "total_cap": {"units": "provider_jobs", "value": 1},
            "cases": [{
                "case_id": "fixed-control",
                "type": "boltz",
                "job_name": "fixed-control-job",
                "site_id": "A5_positive_control_fixed_target",
                "settings": settings,
                "input_sha256": "b" * 64,
                "normalized_request_digest": canonical_digest({"type": "boltz", "settings": settings}),
                "cap": {"units": "provider_jobs", "value": 1},
            }],
        }
        write_json(self.root / "fixed.json", package)

    def test_fixed_template_registration_is_required_and_submits_once(self):
        self.fixed_target_package()
        client = FakeClient(files=["account/target_5LJY_gc_disulfide_aware.pdb"])
        result = submit_approved_pilot(self.root, "fixed.json", self.root / "fixed-live", client=client, approval_evidence="One fixed control approved")
        self.assertEqual(client.submitted, ["fixed-control-job"])
        self.assertEqual(result["provider_compute_jobs_created"], 1)
        self.assertEqual(result["submission_attempts"], 1)

    def test_historical_target_does_not_substitute_for_fixed_template(self):
        self.fixed_target_package()
        client = FakeClient(files=["target_5LJY_gc.pdb"])
        with self.assertRaisesRegex(RealIntegrationError, "target file is no longer registered"):
            submit_approved_pilot(self.root, "fixed.json", self.root / "fixed-live", client=client)
        self.assertEqual(client.submitted, [])

    def test_batch_receipt_label_falls_back_to_approved_job_name(self):
        client = FakeClient()
        client.rows["job-0"] = {"JobName": "job-0", "Type": "batch", "batchStatus": "Running"}
        record = {"job_name": "job-0", "submission": {"stored_job_name": "job-0 batch"}}
        self.assertEqual(_lookup_job_name(client, record), "job-0")


if __name__ == "__main__":
    unittest.main()
