from pathlib import Path

from stage1.evidence import latest_directory
from stage1.provider.client import TamarindClient
from stage1.provider.mock_checks import run_mock_contract_checks
from stage1.util import canonical_digest, read_json, utc_now, write_json


QUESTIONS = [
    ("account_validation", "Does account-scoped /validate-job accept the normalized request, and which defaults does it add?"),
    ("job_lifecycle", "What queue time, runtime, terminal status, and output inventory are observed for a live baseline?"),
    ("settled_cost", "What settled job-level WeightedHours or account ledger delta is observed for the baseline?"),
    ("numDesigns", "Does RFdiffusion numDesigns expand into one provider job or multiple billed jobs?"),
    ("verification", "Does verify=true create additional billed jobs?"),
    ("samples_and_seeds", "How are samples and seeds counted as requests, provider jobs, outputs, and billed units?"),
    ("batch_pricing", "How does billing change when exactly one design, verification, sample, or seed parameter is varied?"),
]


def local_validate(request, tool):
    settings = request.get("settings")
    errors = []
    checks = []
    conditional_requirements = []
    if request.get("type") != tool.get("type"):
        errors.append("Request type does not match public catalog tool")
    if tool.get("finetune"):
        errors.append("Finetuning tools must not use the ordinary submit-job baseline")
    if not isinstance(settings, dict):
        errors.append("Settings must be an object")
        settings = {}
    for parameter in tool.get("requiredSettings", []):
        name = parameter["name"]
        if parameter.get("tasks") or parameter.get("conditionals"):
            conditional_requirements.append(name)
            continue
        value = settings.get(name)
        present = value is not None and value != "" and value != []
        checks.append({"field": name, "required": True, "present": present})
        if not present:
            errors.append(f"Missing required setting: {name}")
            continue
        if parameter.get("type") == "sequence":
            if not isinstance(value, str):
                errors.append(f"{name} must be a sequence string")
                continue
            compact = "".join(value.split())
            if parameter.get("maxLength") is not None and len(compact) > int(parameter["maxLength"]):
                errors.append(f"{name} exceeds maxLength")
            alphabet = parameter.get("alphabet")
            if alphabet and any(character not in alphabet for character in compact):
                errors.append(f"{name} contains a character outside the documented alphabet")
            if parameter.get("singleChain") and ":" in compact:
                errors.append(f"{name} requires one chain")
        if parameter.get("list") is True and not isinstance(value, list):
            errors.append(f"{name} must be an array")
        options = parameter.get("options")
        if options and value not in options:
            errors.append(f"{name} is outside the documented options")
        if parameter.get("lowerBound") is not None and value < parameter["lowerBound"]:
            errors.append(f"{name} is below lowerBound")
        if parameter.get("upperBound") is not None and value > parameter["upperBound"]:
            errors.append(f"{name} is above upperBound")
    return {
        "valid": not errors and not conditional_requirements,
        "errors": errors,
        "checks": checks,
        "conditional_requirements_not_evaluated": conditional_requirements,
        "limitations": [
            "Public catalog validation covers documented required settings, not account entitlements or optional-field defaults.",
            "Account-scoped /validate-job was not called.",
        ],
    }


def unknown_questions():
    return [{"id": question_id, "status": "unknown", "question": question} for question_id, question in QUESTIONS]


def run_provider_preflight(root, audit_dir=None, transport=None):
    root = Path(root)
    audit_dir = Path(audit_dir) if audit_dir else latest_directory(root)
    target_audit = read_json(audit_dir / "target_audit.json")
    config_path = root / "config" / "provider_baseline.json"
    config = read_json(config_path)
    client = TamarindClient(config["base_url"], transport=transport)
    catalog, tool = client.public_catalog(config["request"]["type"])
    validation = local_validate(config["request"], tool)
    mock_checks = run_mock_contract_checks()
    mocks_pass = all(check["status"] == "pass" for check in mock_checks)
    request_digest = canonical_digest(config["request"])
    status = "dry_run" if validation["valid"] and mocks_pass else "failed"
    output = {
        "schema_version": 1,
        "run_id": target_audit["run_id"],
        "generated_at": utc_now(),
        "provider": "tamarind",
        "status": status,
        "execution_mode": "public_catalog_dry_run",
        "live_job_submitted": False,
        "request": {
            **config["request"],
            "request_digest": request_digest,
            "proposed_job_name": f"stage1-{config['request']['type']}-{request_digest[:10]}",
        },
        "example_provenance": config["example_provenance"],
        "public_catalog": {
            "status": "observed",
            "scope": "unauthenticated_public_documentation",
            "retrieved_at": utc_now(),
            "source_url": f"https://app.tamarind.bio/tools.json?type={config['request']['type']}",
            "catalog_count": catalog.get("count"),
            "tool": {
                key: tool[key]
                for key in ("type", "displayName", "description", "finetune", "requiredSettings")
                if key in tool
            },
        },
        "local_validation": validation,
        "account_validation": {
            "status": "not_attempted",
            "reason": "No credential was read and no account-scoped endpoint was called.",
        },
        "behavior": [
            {
                "id": "public_tool_contract",
                "status": "observed",
                "scope": "public_catalog",
                "evidence": "public_catalog.tool",
            },
            {
                "id": "remote_validate_job_contract",
                "status": "documented",
                "scope": "provider_documentation",
                "source": "https://app.tamarind.bio/api-docs/validate-job",
            },
            *[{"id": question_id, "status": "unknown", "scope": "live_account"} for question_id, _ in QUESTIONS],
        ],
        "questions": unknown_questions(),
        "live_submission": config["live_submission"],
        "mock_contract_checks": mock_checks,
        "documentation": config["documentation"],
        "summary": {
            "public_catalog_tool": f"{tool['type']} observed in the unauthenticated catalog",
            "local_payload_validation": "pass; required settings only" if validation["valid"] else "failed",
            "live_provider_jobs": 0,
            "settled_cost": "unknown",
            "rf_diffusion_batch_semantics": "unknown; the nonviral ESMFold example cannot establish them",
        },
        "interpretation_limits": [
            "Public catalog observation is not account-scoped validation or a live compute result.",
            "Mock failures test client behavior only and never establish provider failure rates or billing.",
            "No baseline cost, batch pricing, runtime, output inventory, or ledger delta was observed.",
        ],
    }
    write_json(audit_dir / "provider_preflight.json", output)
    return output, audit_dir
