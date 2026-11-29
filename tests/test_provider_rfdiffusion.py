import copy
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from stage1.provider.client import ProviderHTTPError, ProviderTransportError, submit_with_reconciliation
from stage1.provider.mock_checks import ScriptedTransport, response, run_mock_contract_checks
from stage1.provider.rfdiffusion_preflight import (
    main,
    materialize_variants,
    run_rfdiffusion_preflight,
    validate_experiment_contract,
    validate_rfdiffusion_request,
)
from stage1.util import canonical_digest, read_json, write_json


ROOT = Path(__file__).resolve().parents[1]
CATALOG = {
    "count": 1,
    "tools": [
        {
            "type": "rfdiffusion",
            "displayName": "RFdiffusion",
            "description": "Design or diversify proteins",
            "finetune": False,
            "taskSetting": "task",
            "requiredSettings": [
                {
                    "name": "task",
                    "type": "task",
                    "required": False,
                    "default": "Motif Scaffolding",
                    "options": ["Custom Contigs", "Binder Design", "Motif Scaffolding", "Partial Diffusion"],
                },
                {
                    "name": "pdbFile",
                    "type": "pdb",
                    "extension": ["pdb", "cif"],
                    "tasks": ["Custom Contigs", "Binder Design", "Motif Scaffolding", "Partial Diffusion"],
                },
                {"name": "contigs", "type": "string", "tasks": ["Custom Contigs"]},
                {"name": "targetChains", "type": "chains", "list": True, "example": ["A"], "tasks": ["Binder Design"]},
                {"name": "binderLength", "type": "string", "tasks": ["Binder Design"]},
                {"name": "designedChain", "type": "chain", "tasks": ["Partial Diffusion"]},
                {"name": "diffusedResidues", "type": "selectResidues", "tasks": ["Partial Diffusion"]},
                {"name": "interfaceResidues", "type": "selectResidues", "tasks": ["Motif Scaffolding"]},
            ],
        }
    ],
}


def experiment_config():
    return read_json(ROOT / "config" / "provider_experiments.json")


class RFdiffusionValidationTests(unittest.TestCase):
    def test_documented_nonviral_baseline_matches_public_task_schema(self):
        result = validate_rfdiffusion_request(experiment_config()["baseline"]["request"], CATALOG["tools"][0])
        self.assertTrue(result["valid"], result)
        self.assertEqual(result["selected_task"], "Binder Design")
        self.assertEqual(result["settings_not_checkable_from_public_catalog"], [])
        required = {check["field"] for check in result["checks"] if check.get("required")}
        self.assertEqual(required, {"task", "pdbFile", "targetChains", "binderLength"})

    def test_task_branches_are_not_a_joint_required_field_list(self):
        request = {
            "type": "rfdiffusion",
            "settings": {"task": "Custom Contigs", "pdbFile": "example.pdb", "contigs": "10-40/A1-10/10-40"},
        }
        result = validate_rfdiffusion_request(request, CATALOG["tools"][0])
        self.assertTrue(result["valid"], result)
        fields = {check["field"] for check in result["checks"]}
        self.assertNotIn("targetChains", fields)
        self.assertNotIn("binderLength", fields)

    def test_missing_structure_and_wrong_chain_shape_fail_locally(self):
        request = copy.deepcopy(experiment_config()["baseline"]["request"])
        del request["settings"]["pdbFile"]
        missing = validate_rfdiffusion_request(request, CATALOG["tools"][0])
        request["settings"]["pdbFile"] = "insulin_target.pdb"
        request["settings"]["targetChains"] = "A"
        wrong_shape = validate_rfdiffusion_request(request, CATALOG["tools"][0])
        self.assertFalse(missing["valid"])
        self.assertFalse(wrong_shape["valid"])
        self.assertTrue(any("pdbFile" in error for error in missing["errors"]))
        self.assertTrue(any("array" in error for error in wrong_shape["errors"]))

    def test_documented_optional_values_are_checked_without_inventing_fields(self):
        request = copy.deepcopy(experiment_config()["baseline"]["request"])
        request["settings"]["numDesigns"] = "0"
        request["settings"]["verify"] = "false"
        result = validate_rfdiffusion_request(request, CATALOG["tools"][0])
        self.assertFalse(result["valid"])
        self.assertEqual(len(result["errors"]), 2)


class ExperimentContractTests(unittest.TestCase):
    def setUp(self):
        self.config = experiment_config()

    def test_contract_has_four_independent_single_factor_variants(self):
        result = validate_experiment_contract(self.config)
        self.assertTrue(result["valid"], result)
        self.assertEqual(result["variant_count"], 4)
        for variant in self.config["variants"]:
            self.assertEqual(len(variant["changes"]), 1)
            self.assertEqual(set(variant["planned_counts"]), {"requests", "provider_jobs", "returned_artifacts", "billed_units"})
            self.assertEqual(variant["planned_counts"]["requests"], 1)
            for name in ("provider_jobs", "returned_artifacts", "billed_units"):
                self.assertIsNone(variant["planned_counts"][name])

    def test_materialization_changes_exactly_one_documented_setting(self):
        baseline = self.config["baseline"]["request"]["settings"]
        variants = {variant["id"]: variant for variant in materialize_variants(self.config)}
        for variant_id, field, value in (("numdesigns-two", "numDesigns", "2"), ("verify-true", "verify", True)):
            variant = variants[variant_id]
            changed = {
                key
                for key in set(baseline) | set(variant["request"]["settings"])
                if baseline.get(key) != variant["request"]["settings"].get(key)
            }
            self.assertEqual(changed, {field})
            self.assertEqual(variant["request"]["settings"][field], value)
            self.assertEqual(variant["request_digest"], canonical_digest(variant["request"]))
        for variant_id in ("samples-two", "seeds-two"):
            self.assertIsNone(variants[variant_id]["request"])
            self.assertIsNone(variants[variant_id]["request_digest"])
            self.assertEqual(variants[variant_id]["status"], "blocked_unresolved_provider_setting")

    def test_multiple_changes_and_fabricated_sample_setting_are_rejected(self):
        multiple = copy.deepcopy(self.config)
        multiple["variants"][0]["changes"].append(multiple["variants"][1]["changes"][0])
        self.assertFalse(validate_experiment_contract(multiple)["valid"])
        fabricated = copy.deepcopy(self.config)
        fabricated["variants"][2]["changes"][0]["provider_setting"] = "samples"
        fabricated["variants"][2]["settings_patch"] = {"samples": 2}
        result = validate_experiment_contract(fabricated)
        self.assertFalse(result["valid"])
        self.assertTrue(any("manufacture" in error for error in result["errors"]))

    def test_combinations_and_total_cap_remain_unapproved_and_unknown(self):
        self.assertEqual(self.config["combination_policy"]["status"], "unknown_untested")
        self.assertFalse(self.config["combination_policy"]["tested"])
        self.assertFalse(self.config["approval"]["live_submission_approved"])
        self.assertIsNone(self.config["approval"]["total_spend_cap"]["value"])
        self.assertIsNone(self.config["approval"]["total_spend_cap"]["units"])


class MockRecoveryTests(unittest.TestCase):
    def test_all_public_shape_recovery_and_redaction_mocks_pass(self):
        results = run_mock_contract_checks()
        self.assertTrue(all(result["status"] == "pass" for result in results), results)
        self.assertTrue(all(result["evidence_type"] == "mock" for result in results))
        names = {result["name"] for result in results}
        self.assertTrue(
            {
                "normalized_settings",
                "terminal_states",
                "pagination",
                "submission_timeout_reconciliation",
                "submission_5xx_reconciliation",
                "approval_and_cap_enforcement",
                "signed_url_and_key_redaction",
                "validation_result_redaction",
            }.issubset(names)
        )

    def test_non_5xx_submission_rejection_is_not_retried_or_reconciled(self):
        transport = ScriptedTransport([response({"error": "mock rejection"}, 400)])
        from stage1.provider.client import TamarindClient

        client = TamarindClient(api_key="mock", transport=transport)
        request = {"type": "rfdiffusion", "settings": {"task": "Binder Design", "numDesigns": "1"}}
        digest = canonical_digest(request)
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaises(ProviderHTTPError):
                submit_with_reconciliation(
                    client,
                    request,
                    request["settings"],
                    "job",
                    digest,
                    1.0,
                    0.1,
                    Path(temporary) / "intent.json",
                )
        self.assertEqual(len(transport.calls), 1)
        self.assertEqual(transport.calls[0]["method"], "POST")

    def test_submit_429_is_never_retried(self):
        transport = ScriptedTransport([response({"error": "mock rate limit"}, 429, {"Retry-After": "0"})])
        from stage1.provider.client import TamarindClient

        client = TamarindClient(api_key="mock", transport=transport)
        request = {"type": "rfdiffusion", "settings": {"task": "Binder Design", "numDesigns": "1"}}
        with self.assertRaises(ProviderHTTPError) as caught:
            client.submit_normalized("job", request, request["settings"])

        self.assertEqual(caught.exception.status, 429)
        self.assertEqual(len(transport.calls), 1)
        self.assertEqual(transport.calls[0]["method"], "POST")

    def test_failed_5xx_reconciliation_forbids_retry(self):
        transport = ScriptedTransport(
            [ProviderTransportError("mock timeout"), response({"error": "mock unavailable"}, 503)]
        )
        from stage1.provider.client import TamarindClient

        client = TamarindClient(api_key="mock", transport=transport)
        request = {"type": "rfdiffusion", "settings": {"task": "Binder Design", "numDesigns": "1"}}
        with tempfile.TemporaryDirectory() as temporary:
            result = submit_with_reconciliation(
                client,
                request,
                request["settings"],
                "job",
                canonical_digest(request),
                1.0,
                0.1,
                Path(temporary) / "intent.json",
            )
        self.assertEqual(result["status"], "unresolved")
        self.assertTrue(result["retry_forbidden"])
        self.assertEqual(result["submission_attempts"], 1)
        self.assertEqual(len([call for call in transport.calls if call["method"] == "POST"]), 1)


class PreflightArtifactTests(unittest.TestCase):
    def make_audit(self, root):
        audit_dir = root / "audit"
        write_json(audit_dir / "target_audit.json", {"run_id": "audit-mock"})
        return audit_dir

    def test_artifact_separates_evidence_and_writes_only_to_output_dir(self):
        with tempfile.TemporaryDirectory() as temporary:
            temporary_root = Path(temporary)
            audit_dir = self.make_audit(temporary_root)
            output_dir = temporary_root / "output"
            transport = ScriptedTransport([response(CATALOG)])
            artifact, output_path = run_rfdiffusion_preflight(ROOT, audit_dir, output_dir, transport=transport)
            self.assertEqual(artifact["status"], "dry_run_local_valid")
            self.assertFalse(artifact["live_submitted"])
            self.assertFalse(artifact["live_job_submitted"])
            self.assertEqual(artifact["proposed_request"]["type"], "rfdiffusion")
            self.assertEqual(
                artifact["request_digest"],
                canonical_digest(
                    {"type": artifact["proposed_request"]["type"], "settings": artifact["proposed_request"]["settings"]}
                ),
            )
            self.assertEqual(output_path, output_dir / "rfdiffusion_dry_run.json")
            self.assertEqual([path.name for path in output_dir.iterdir()], ["rfdiffusion_dry_run.json"])
            self.assertEqual([path.name for path in audit_dir.iterdir()], ["target_audit.json"])
            self.assertEqual(len(transport.calls), 1)
            self.assertIn("tools.json", transport.calls[0]["url"])
            self.assertNotIn("validate-job", transport.calls[0]["url"])
            evidence_types = {row["evidence_type"] for row in artifact["evidence_classification"]}
            self.assertEqual(
                evidence_types,
                {
                    "observed_public_documentation",
                    "documented_provider_contract",
                    "local_validation",
                    "local_mock",
                    "unknown_account_live_behavior",
                },
            )
            self.assertTrue(artifact["provenance"]["baseline"]["input"]["nonviral"])
            self.assertFalse(artifact["provenance"]["baseline"]["hantaan_target_used"])
            self.assertIsNone(artifact["smallest_supported_settings"]["samples"]["value"])
            self.assertIsNone(artifact["smallest_supported_settings"]["seeds"]["value"])
            self.assertEqual(artifact["summary"]["live_submission_requests_this_dry_run"], 0)
            self.assertIsNone(artifact["summary"]["billed_units_this_dry_run"])
            serialized = json.dumps(artifact)
            for secret in ("api-key-value", "signed-secret", "authorization-value"):
                self.assertNotIn(secret, serialized)

    def test_main_supports_the_required_cli_arguments(self):
        with tempfile.TemporaryDirectory() as temporary:
            temporary_root = Path(temporary)
            audit_dir = self.make_audit(temporary_root)
            output_dir = temporary_root / "cli-output"
            with patch(
                "stage1.provider.rfdiffusion_preflight.TamarindClient.public_catalog",
                return_value=(CATALOG, CATALOG["tools"][0]),
            ):
                stdout = io.StringIO()
                with redirect_stdout(stdout):
                    exit_code = main(
                        [
                            "--root",
                            str(ROOT),
                            "--audit-dir",
                            str(audit_dir),
                            "--output-dir",
                            str(output_dir),
                        ]
                    )
            self.assertEqual(exit_code, 0)
            self.assertFalse(json.loads(stdout.getvalue())["live_submitted"])
            self.assertTrue((output_dir / "rfdiffusion_dry_run.json").exists())
            self.assertEqual([path.name for path in audit_dir.iterdir()], ["target_audit.json"])

    def test_public_catalog_failure_still_writes_an_incomplete_local_artifact(self):
        with tempfile.TemporaryDirectory() as temporary:
            temporary_root = Path(temporary)
            audit_dir = self.make_audit(temporary_root)
            output_dir = temporary_root / "output"
            transport = ScriptedTransport([ProviderTransportError("mock public outage")])
            artifact, _ = run_rfdiffusion_preflight(ROOT, audit_dir, output_dir, transport=transport)
            self.assertEqual(artifact["status"], "dry_run_incomplete")
            self.assertEqual(artifact["public_documentation_observation"]["status"], "unavailable")
            self.assertFalse(artifact["local_validation"]["valid"])
            self.assertFalse(artifact["live_submitted"])
            self.assertTrue((output_dir / "rfdiffusion_dry_run.json").exists())


if __name__ == "__main__":
    unittest.main()
