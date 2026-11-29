import json
import tempfile
import unittest
from pathlib import Path

from stage1.provider.client import LiveApprovalError, ProviderHTTPError, TamarindClient, submit_with_reconciliation
from stage1.provider.mock_checks import ScriptedTransport, response, run_mock_contract_checks
from stage1.provider.preflight import local_validate, run_provider_preflight
from stage1.util import write_json


CATALOG = {
    "count": 1,
    "tools": [
        {
            "type": "esmfold",
            "displayName": "ESMFold",
            "description": "Predict protein structure",
            "finetune": False,
            "requiredSettings": [
                {"name": "sequence", "type": "sequence", "alphabet": "ACDEFGHIKLMNPQRSTVWY:", "maxLength": 2048}
            ],
        }
    ],
}


class LocalValidationTests(unittest.TestCase):
    def test_nonviral_example_passes_public_catalog_validation(self):
        result = local_validate({"type": "esmfold", "settings": {"sequence": "MKTAYIAKQR"}}, CATALOG["tools"][0])
        self.assertTrue(result["valid"])

    def test_missing_or_invalid_sequence_fails(self):
        missing = local_validate({"type": "esmfold", "settings": {}}, CATALOG["tools"][0])
        invalid = local_validate({"type": "esmfold", "settings": {"sequence": "MJ"}}, CATALOG["tools"][0])
        self.assertFalse(missing["valid"])
        self.assertFalse(invalid["valid"])

    def test_conditional_requirements_need_account_schema(self):
        tool = {"type": "tool", "finetune": False, "requiredSettings": [{"name": "conditional", "tasks": ["task"]}]}
        result = local_validate({"type": "tool", "settings": {}}, tool)
        self.assertFalse(result["valid"])
        self.assertEqual(result["conditional_requirements_not_evaluated"], ["conditional"])


class MockContractTests(unittest.TestCase):
    def test_all_failure_and_recovery_mocks_pass(self):
        results = run_mock_contract_checks()
        self.assertTrue(all(result["status"] == "pass" for result in results), results)
        self.assertTrue(all(result["evidence_type"] == "mock" for result in results))

    def test_http_error_detail_is_redacted(self):
        client = TamarindClient(
            api_key="mock",
            transport=ScriptedTransport([response({"error": "bad", "x-api-key": "secret-value"}, 400)]),
        )
        with self.assertRaises(ProviderHTTPError) as caught:
            client.validate({"type": "esmfold", "settings": {}})

        self.assertEqual(caught.exception.detail["x-api-key"], "<redacted>")
        self.assertNotIn("secret-value", json.dumps(caught.exception.detail))

    def test_live_submission_rejects_unapproved_request(self):
        transport = ScriptedTransport([])
        client = TamarindClient(api_key="mock", transport=transport)
        request = {"type": "esmfold", "settings": {"sequence": "ACD"}}
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaises(LiveApprovalError):
                submit_with_reconciliation(
                    client,
                    request,
                    request["settings"],
                    "job",
                    "wrong-digest",
                    1.0,
                    0.1,
                    Path(temporary) / "intent.json",
                )
        self.assertEqual(transport.calls, [])


class PreflightArtifactTests(unittest.TestCase):
    def test_dry_run_separates_observed_documented_and_unknown(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            audit_dir = root / "artifacts" / "stage1" / "audit-test"
            write_json(audit_dir / "target_audit.json", {"run_id": "audit-test"})
            write_json(
                root / "config" / "provider_baseline.json",
                {
                    "base_url": "https://app.tamarind.bio/api",
                    "request": {"type": "esmfold", "settings": {"sequence": "MKTAYIAKQR"}},
                    "example_provenance": {"kind": "provider_supplied_nonviral_example"},
                    "documentation": ["https://app.tamarind.bio/api-docs/validate-job"],
                    "live_submission": {"approved": False, "spend_cap": None},
                },
            )
            transport = ScriptedTransport([response(CATALOG)])

            artifact, _ = run_provider_preflight(root, audit_dir, transport=transport)

            self.assertEqual(artifact["status"], "dry_run")
            self.assertFalse(artifact["live_job_submitted"])
            self.assertEqual(len(transport.calls), 1)
            self.assertIn("tools.json", transport.calls[0]["url"])
            statuses = {behavior["status"] for behavior in artifact["behavior"]}
            self.assertEqual(statuses, {"observed", "documented", "unknown"})
            self.assertTrue(all(question["status"] == "unknown" for question in artifact["questions"]))
            serialized = json.dumps(artifact)
            self.assertNotIn("x-api-key", serialized)
            self.assertNotIn("X-Amz-Signature", serialized)
            self.assertTrue((audit_dir / "provider_preflight.json").exists())


if __name__ == "__main__":
    unittest.main()
