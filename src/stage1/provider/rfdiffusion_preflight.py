import argparse
import copy
import json
import re
import sys
from pathlib import Path

from stage1.provider.client import ProviderError, TamarindClient
from stage1.provider.mock_checks import run_mock_contract_checks
from stage1.provider.preflight import QUESTIONS, unknown_questions
from stage1.util import Stage1Error, canonical_digest, read_json, utc_now, write_json


COUNT_NAMES = ("requests", "provider_jobs", "returned_artifacts", "billed_units")
DOCUMENTED_CONTRACTS = [
    {
        "id": "account_normalization",
        "evidence_type": "documented_provider_contract",
        "status": "documented_not_called",
        "source": "https://app.tamarind.bio/api-docs/validate-job",
        "contract": "A successful account validation returns normalized settings for submission; this worker did not call it.",
    },
    {
        "id": "job_reconciliation",
        "evidence_type": "documented_provider_contract",
        "status": "documented_not_called",
        "source": "https://app.tamarind.bio/api-docs/jobs",
        "contract": "Stored names, terminal states, batch children, and startKey pagination are provider contracts, not live observations here.",
    },
    {
        "id": "result_retrieval",
        "evidence_type": "documented_provider_contract",
        "status": "documented_not_called",
        "source": "https://app.tamarind.bio/api-docs/result",
        "contract": "Result URLs are sensitive provider artifacts; no result was requested or downloaded.",
    },
]


def present(value):
    return value is not None and value != "" and value != []


def validate_rfdiffusion_request(request, tool):
    settings = request.get("settings")
    errors = []
    checks = []
    unresolved_conditionals = []
    if request.get("type") != "rfdiffusion" or tool.get("type") != "rfdiffusion":
        errors.append("Request and public catalog tool must both be rfdiffusion")
    if tool.get("finetune"):
        errors.append("The ordinary submit-job contract is not applicable to a finetuning tool")
    if not isinstance(settings, dict):
        settings = {}
        errors.append("Settings must be an object")
    parameters = tool.get("requiredSettings", [])
    by_name = {parameter.get("name"): parameter for parameter in parameters}
    selector_name = tool.get("taskSetting", "task")
    selector = by_name.get(selector_name, {})
    selected_task = settings.get(selector_name, selector.get("default"))
    if not present(selected_task):
        errors.append(f"Missing task selector: {selector_name}")
    elif selector.get("options") and selected_task not in selector["options"]:
        errors.append(f"{selector_name} is outside the documented options")
    checks.append({"field": selector_name, "required": True, "present": present(selected_task), "value": selected_task})
    for parameter in parameters:
        name = parameter.get("name")
        if not name or name == selector_name:
            continue
        if parameter.get("tasks") and selected_task not in parameter["tasks"]:
            continue
        if parameter.get("conditionals"):
            unresolved_conditionals.append(name)
            continue
        value = settings.get(name)
        is_present = present(value)
        checks.append({"field": name, "required": True, "present": is_present, "task": selected_task})
        if not is_present:
            errors.append(f"Missing required setting for {selected_task}: {name}")
            continue
        expected_type = parameter.get("type")
        if (parameter.get("list") is True or expected_type == "chains") and not isinstance(value, list):
            errors.append(f"{name} must use the documented array representation")
            continue
        if expected_type == "chains" and (not value or not all(isinstance(item, str) and item for item in value)):
            errors.append(f"{name} must be a nonempty array of chain IDs")
        if expected_type in {"string", "pdb", "chain", "selectResidues", "dropdown"} and not isinstance(value, str):
            errors.append(f"{name} must be a string")
            continue
        if expected_type == "pdb" and isinstance(value, str) and "\n" not in value:
            extensions = parameter.get("extension", [])
            if extensions and not any(value.lower().endswith("." + extension.lower()) for extension in extensions):
                errors.append(f"{name} has an extension outside the documented options")
        options = parameter.get("options")
        if options and value not in options:
            errors.append(f"{name} is outside the documented options")
        for bound_name, comparison in (("lowerBound", lambda a, b: a < b), ("upperBound", lambda a, b: a > b)):
            if parameter.get(bound_name) is not None:
                try:
                    outside = comparison(value, parameter[bound_name])
                except TypeError:
                    outside = True
                if outside:
                    errors.append(f"{name} is outside {bound_name}")
    if "numDesigns" in settings:
        value = settings["numDesigns"]
        if isinstance(value, bool) or not re.fullmatch(r"[1-9][0-9]*", str(value)):
            errors.append("numDesigns must be a positive integer or its documented decimal-string representation")
        checks.append({"field": "numDesigns", "required": False, "present": True, "documented_optional": True})
    if "verify" in settings:
        if not isinstance(settings["verify"], bool):
            errors.append("verify must be a boolean")
        checks.append({"field": "verify", "required": False, "present": True, "documented_optional": True})
    public_names = set(by_name) | {"numDesigns", "verify"}
    return {
        "valid": not errors and not unresolved_conditionals,
        "scope": "local_public_required_settings_and_documented_optional_types_only",
        "selected_task": selected_task,
        "errors": errors,
        "checks": checks,
        "conditional_requirements_not_evaluated": unresolved_conditionals,
        "settings_not_checkable_from_public_catalog": sorted(set(settings) - public_names),
        "limitations": [
            "The public catalog omits optional fields and does not check account entitlement, file registration, residue mapping, or normalization.",
            "A locally valid request is not a normalized or provider-accepted request.",
        ],
    }


def validate_experiment_contract(config):
    errors = []
    baseline = config.get("baseline", {})
    request = baseline.get("request", {})
    if config.get("tool_type") != "rfdiffusion" or request.get("type") != "rfdiffusion":
        errors.append("The experiment baseline must be RFdiffusion-specific")
    factors = config.get("factor_contract", {})
    required_factors = {"numDesigns", "verify", "samples", "seeds"}
    if set(factors) != required_factors:
        errors.append("The factor contract must contain exactly numDesigns, verify, samples, and seeds")
    for name in ("numDesigns", "verify"):
        if request.get("settings", {}).get(name) != factors.get(name, {}).get("baseline_value"):
            errors.append(f"Baseline setting does not match factor contract: {name}")
    variant_ids = set()
    for variant in config.get("variants", []):
        variant_id = variant.get("id")
        if not variant_id or variant_id in variant_ids:
            errors.append("Variant IDs must be nonempty and unique")
        variant_ids.add(variant_id)
        changes = variant.get("changes", [])
        if len(changes) != 1:
            errors.append(f"{variant_id}: exactly one changed factor is required")
            continue
        change = changes[0]
        factor = change.get("factor")
        if factor not in required_factors:
            errors.append(f"{variant_id}: unknown factor {factor}")
        if set(variant.get("planned_counts", {})) != set(COUNT_NAMES):
            errors.append(f"{variant_id}: request, job, artifact, and billed-unit counts must remain separate")
        patch = variant.get("settings_patch")
        if variant.get("status") == "blocked_unresolved_provider_setting":
            if patch is not None or change.get("provider_setting") is not None:
                errors.append(f"{variant_id}: an unresolved factor cannot manufacture a settings patch")
        else:
            expected = {change.get("provider_setting"): change.get("to")}
            if patch != expected:
                errors.append(f"{variant_id}: settings patch must contain exactly the declared factor change")
            if factor in {"samples", "seeds"}:
                errors.append(f"{variant_id}: unresolved sample/seed factors cannot be proposed as requests")
    if config.get("combination_policy", {}).get("status") != "unknown_untested":
        errors.append("Untested factor combinations must remain explicitly unknown")
    approval = config.get("approval", {})
    if approval.get("live_submission_approved") is not False:
        errors.append("This dry-run configuration must not assert live approval")
    if set(config.get("counting_contract", {}).get("dimensions", {})) != set(COUNT_NAMES):
        errors.append("The counting contract must define all four independent dimensions")
    return {"valid": not errors, "errors": errors, "variant_count": len(config.get("variants", []))}


def materialize_variants(config):
    baseline_request = config["baseline"]["request"]
    materialized = []
    for variant in config.get("variants", []):
        change = variant["changes"][0]
        row = {
            "id": variant["id"],
            "status": variant["status"],
            "changed_factor": change,
            "question": variant["question"],
            "planned_counts": variant["planned_counts"],
            "combinations": "unknown_untested",
        }
        if variant.get("settings_patch") is None:
            row.update(
                {
                    "request": None,
                    "request_digest": None,
                    "unresolved": config["factor_contract"][change["factor"]],
                    "live_submission_ready": False,
                }
            )
        else:
            request = copy.deepcopy(baseline_request)
            request["settings"].update(variant["settings_patch"])
            row.update(
                {
                    "request": request,
                    "request_kind": "local_unnormalized",
                    "request_digest": canonical_digest(request),
                    "live_submission_ready": False,
                }
            )
        materialized.append(row)
    return materialized


def smallest_supported_settings(config):
    factors = config["factor_contract"]
    return {
        "numDesigns": {
            "value": 1,
            "request_value": factors["numDesigns"]["baseline_value"],
            "status": "documented_default_and_smallest_positive_design_count",
            "source": factors["numDesigns"]["source"],
        },
        "verify": {
            "value": False,
            "status": "documented_boolean_choice_with_least_optional_verification_work",
            "source": factors["verify"]["source"],
            "billing_implication": "unknown",
        },
        "samples": {
            "value": None,
            "provider_setting": None,
            "status": factors["samples"]["status"],
            "required_resolution": factors["samples"]["required_resolution"],
        },
        "seeds": {
            "value": None,
            "provider_setting": None,
            "status": factors["seeds"]["status"],
            "required_resolution": factors["seeds"]["required_resolution"],
        },
    }


def run_rfdiffusion_preflight(root, audit_dir, output_dir, transport=None):
    root = Path(root)
    audit_dir = Path(audit_dir)
    output_dir = Path(output_dir)
    target_audit = read_json(audit_dir / "target_audit.json")
    config_path = root / "config" / "provider_experiments.json"
    config = read_json(config_path)
    contract = validate_experiment_contract(config)
    request = copy.deepcopy(config["baseline"]["request"])
    request_digest = canonical_digest(request)
    client = TamarindClient(config["base_url"], transport=transport)
    catalog_error = None
    catalog = None
    tool = None
    try:
        catalog, tool = client.public_catalog("rfdiffusion")
        validation = validate_rfdiffusion_request(request, tool)
    except ProviderError as error:
        catalog_error = str(error)
        validation = {
            "valid": False,
            "scope": "local_public_required_settings_and_documented_optional_types_only",
            "errors": ["Public RFdiffusion catalog was unavailable; local catalog validation could not run"],
            "checks": [],
        }
    mock_checks = run_mock_contract_checks()
    mocks_pass = all(check["status"] == "pass" for check in mock_checks)
    variants = materialize_variants(config)
    if tool is not None:
        for variant in variants:
            if variant["request"] is not None:
                variant_validation = validate_rfdiffusion_request(variant["request"], tool)
                variant["local_validation"] = {
                    "valid": variant_validation["valid"],
                    "errors": variant_validation["errors"],
                }
    baseline_ready = validation["valid"] and contract["valid"]
    status = "dry_run_local_valid" if baseline_ready and mocks_pass else "dry_run_incomplete"
    observed_at = utc_now()
    input_provenance = config["baseline"]["provenance"]["input"]
    artifact = {
        "schema_version": 1,
        "run_id": target_audit["run_id"],
        "generated_at": observed_at,
        "provider": "tamarind",
        "tool": "rfdiffusion",
        "status": status,
        "execution_mode": "public_documentation_catalog_and_local_mocks_only",
        "live_submitted": False,
        "live_job_submitted": False,
        "proposed_request": {
            **request,
            "request_kind": "local_unnormalized",
            "request_digest": request_digest,
            "proposed_job_name": f"stage1-rfdiffusion-{request_digest[:10]}",
            "normalization_status": "not_attempted_account_scoped_route_forbidden_in_this_worker",
            "live_submission_ready": False,
            "blocking_requirements": [
                "Register the pinned nonviral public input under the proposed relative name in an authorized later workflow.",
                "Obtain account-scoped normalized settings and inspect all defaults and unrecognized settings.",
                "Approve the normalized request digest, input digest, and positive total spend cap before any live submission.",
            ],
        },
        "request_digest": request_digest,
        "provenance": {
            "config_path": "config/provider_experiments.json",
            "config_digest": canonical_digest(config),
            "baseline": config["baseline"]["provenance"],
            "audit_run_id_only": True,
            "audit_target_used_in_request": False,
            "public_catalog_observed_at": observed_at if catalog is not None else None,
        },
        "public_documentation_observation": {
            "status": "observed" if catalog is not None else "unavailable",
            "scope": "unauthenticated_public_catalog",
            "source_url": "https://app.tamarind.bio/tools.json?type=rfdiffusion",
            "catalog_canonical_digest": canonical_digest(catalog) if catalog is not None else None,
            "catalog_count": catalog.get("count") if catalog is not None else None,
            "tool": {
                key: tool[key]
                for key in ("type", "displayName", "description", "finetune", "taskSetting", "requiredSettings")
                if tool is not None and key in tool
            },
            "error": catalog_error,
            "documentation": config["documentation"],
        },
        "documented_provider_contracts": DOCUMENTED_CONTRACTS,
        "local_validation": {
            **validation,
            "input_file": {
                "reference": input_provenance["reference"],
                "source_sha256": input_provenance["sha256"],
                "upload_performed": False,
                "registration_checked": False,
                "status": "public_source_recorded_provider_registration_unresolved",
            },
        },
        "mock_contract_checks": mock_checks,
        "experiment_contract": {
            "validation": contract,
            "baseline": {
                "id": config["baseline"]["id"],
                "status": config["baseline"]["status"] if validation["valid"] else "local_validation_incomplete",
                "planned_counts": {
                    "requests": 1,
                    "provider_jobs": None,
                    "returned_artifacts": None,
                    "billed_units": None,
                },
            },
            "variants": variants,
            "combination_policy": config["combination_policy"],
            "counting_contract": config["counting_contract"],
            "reconciliation_requirements": config["reconciliation_requirements"],
        },
        "smallest_supported_settings": smallest_supported_settings(config),
        "approval": config["approval"],
        "account_and_live_behavior": {
            "status": "unknown_not_attempted",
            "credentials_read": False,
            "account_scoped_routes_called": False,
            "validate_job_called": False,
            "input_uploaded": False,
            "account_entitlement": "unknown",
            "normalized_defaults": "unknown",
            "job_fan_out": "unknown",
            "runtime": "unknown_not_observed",
            "terminal_behavior": "unknown_not_observed",
            "output_locations_and_inventory": "unknown_not_observed",
            "settled_billed_units": "unknown_not_observed",
        },
        "questions": unknown_questions() + [
            {
                "id": "sample_seed_provider_schema",
                "status": "unknown",
                "question": "Which account-schema fields control RFdiffusion samples and seeds, at which scientific stage, and with what cardinality and bounds?",
            }
        ],
        "evidence_classification": [
            {
                "id": "public_rfdiffusion_catalog",
                "evidence_type": "observed_public_documentation",
                "status": "observed" if catalog is not None else "unavailable",
            },
            {
                "id": "baseline_and_variant_payload_shapes",
                "evidence_type": "local_validation",
                "status": "pass" if validation["valid"] else "incomplete",
            },
            {
                "id": "client_recovery_and_redaction",
                "evidence_type": "local_mock",
                "status": "pass" if mocks_pass else "fail",
            },
            *[
                {
                    "id": contract_row["id"],
                    "evidence_type": "documented_provider_contract",
                    "status": "documented_not_observed_live",
                }
                for contract_row in DOCUMENTED_CONTRACTS
            ],
            *[
                {"id": question_id, "evidence_type": "unknown_account_live_behavior", "status": "unknown"}
                for question_id, _ in QUESTIONS
            ],
        ],
        "summary": {
            "baseline": "local RFdiffusion request only; not normalized, uploaded, submitted, or provider-accepted",
            "numDesigns_and_verify_variants": "independent local one-factor proposals",
            "samples_and_seeds_variants": "defined as abstract one-factor contracts but blocked pending provider schema fields",
            "combinations": "unknown_untested",
            "live_submission_requests_this_dry_run": 0,
            "provider_jobs_this_dry_run": 0,
            "returned_provider_artifacts_this_dry_run": 0,
            "billed_units_this_dry_run": None,
        },
        "interpretation_limits": [
            "No credential, authenticated schema, account validation, upload, live job, result, runtime, or billing observation was used.",
            "The nonviral insulin example establishes a local RFdiffusion request shape, not scientific utility for the Hantaan program or provider acceptance.",
            "The public catalog does not expose optional sample or seed controls; no samples, seed, numSamples, randomSeed, or similar request key is invented.",
            "Requests, provider jobs, returned artifacts, and billed units remain separate counts; null means unknown rather than zero.",
            "Mock timeout, 5xx, terminal, pagination, validation, approval, and redaction checks do not establish live provider behavior or failure rates.",
        ],
    }
    output_path = output_dir / "rfdiffusion_dry_run.json"
    write_json(output_path, artifact)
    return artifact, output_path


def parser():
    result = argparse.ArgumentParser(description="RFdiffusion public/local dry run; never calls authenticated provider routes")
    result.add_argument("--root", default=".", help="Project root containing config/provider_experiments.json")
    result.add_argument("--audit-dir", required=True, help="Audit directory used only for its run ID")
    result.add_argument("--output-dir", required=True, help="Directory for rfdiffusion_dry_run.json")
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        artifact, output_path = run_rfdiffusion_preflight(args.root, args.audit_dir, args.output_dir)
    except (Stage1Error, OSError, KeyError, ValueError, json.JSONDecodeError) as error:
        print(f"rfdiffusion-preflight: {error}", file=sys.stderr)
        return 1
    print(
        json.dumps(
            {
                "status": artifact["status"],
                "live_submitted": artifact["live_submitted"],
                "request_digest": artifact["request_digest"],
                "path": str(output_path),
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
