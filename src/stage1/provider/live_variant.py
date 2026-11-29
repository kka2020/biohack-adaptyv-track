import argparse
import json
import os
import time
from pathlib import Path

from stage1.provider.client import ProviderError, ProviderHTTPError, ProviderTransportError, TamarindClient
from stage1.provider.live_baseline import download_results, ledger_snapshots, poll_job, scrub_account, seconds_between, terminal_status
from stage1.provider.redact import safe_job
from stage1.util import Stage1Error, canonical_digest, read_json, utc_now, write_json


def related_jobs(client, parent_name):
    for attempt in range(3):
        try:
            parent = client.get_job(parent_name)
            related = []
            if parent.get("Type") == "batch" or parent.get("batchStatus") is not None:
                related.extend(client.iter_jobs(batch=parent_name))
            prefixes = (parent_name + "-", parent_name + "_", parent_name + "/")
            for row in client.iter_jobs():
                if row.get("JobName") != parent_name and any(row.get("JobName", "").startswith(prefix) for prefix in prefixes):
                    related.append(row)
            break
        except ProviderHTTPError as error:
            if error.status != 400 or attempt == 2:
                raise
            time.sleep(5)
    unique = {}
    for row in [*related, parent]:
        unique[row["JobName"]] = row
    return unique


def run_live_variant(root, audit_dir, variant_id, output_dir, resume=False):
    root = Path(root)
    audit_dir = Path(audit_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    account_dir = audit_dir / "provider_account"
    approval = read_json(account_dir / f"variant_{'numdesigns' if variant_id == 'numdesigns-two' else 'verify'}_approval.json")
    estimates = read_json(account_dir / "variant_estimates.json")["variants"]
    candidate = next(row for row in estimates if row["id"] == variant_id)
    config = read_json(root / "config" / "provider_experiments.json")
    client = TamarindClient(config["base_url"], api_key=os.environ.get("TAMARIND_API_KEY"))
    request = candidate["request"]
    job_name = approval["job_name"]
    if job_name != f"stage1-{variant_id}-94e2fcedf9" or approval.get("variant_id") != variant_id:
        raise Stage1Error("Variant approval job identity mismatch")
    if not approval.get("approved") or not approval.get("variants_authorized"):
        raise Stage1Error("Variant is not approved")
    payload = {"type": request["type"], "settings": request["settings"]}
    if not resume:
        payload["jobName"] = job_name
    verdict = client.request("POST", "/validate-job", payload=payload).json()
    if not verdict.get("valid") or verdict.get("unrecognized_settings"):
        raise Stage1Error(f"Variant {variant_id} is no longer valid")
    normalized = dict(verdict["normalized"])
    if normalized.get("verifySequences") == "verify-none":
        normalized.pop("verifyTopK", None)
    digest = canonical_digest({"type": request["type"], "settings": normalized})
    if resume and digest != read_json(output_dir / "submission_intent.json")["request_digest"]:
        raise Stage1Error("Resume digest differs from the persisted submission intent")
    if digest != approval["normalized_request_digest"] or digest != candidate["digest"]:
        raise Stage1Error("Variant normalized digest differs from approval")
    if approval["input_sha256"] != config["baseline"]["provenance"]["input"]["sha256"]:
        raise Stage1Error("Variant input digest differs from approval")
    expected_jobs = candidate["estimate"]["numJobs"]
    cap = approval["total_cap"]
    if cap["units"] != "provider_jobs" or cap["value"] < expected_jobs:
        raise Stage1Error("Variant cap is below the provider estimate")
    if approval["total_cap_all_variants"]["value"] != 4:
        raise Stage1Error("Combined variant cap mismatch")
    if resume:
        before = read_json(output_dir / "submission_intent.json")["starting_ledger"]
        submission = {
            "status": "reconciled",
            "stored_job_name": job_name,
            "live_submitted": True,
            "job": client.get_job(job_name),
            "submission_attempts": 1,
            "automatic_retries": 0,
        }
    else:
        before = ledger_snapshots(client)
        write_json(
            output_dir / "submission_intent.json",
            {
                "approval_id": approval["approval_id"],
                "variant_id": variant_id,
                "job_name": job_name,
                "request_digest": digest,
                "normalized_settings_redacted": scrub_account(normalized),
                "estimated_provider_jobs": expected_jobs,
                "cap": cap,
                "submission_attempts": 1,
                "created_at": utc_now(),
                "starting_ledger": before,
            },
        )
        submission = {"status": "pending", "submission_attempts": 1, "automatic_retries": 0, "live_submitted": False}
        try:
            stored_name = client.submit_normalized(job_name, request, normalized)
            submission.update({"status": "submitted", "stored_job_name": stored_name, "live_submitted": True})
        except ProviderTransportError:
            submission["status"] = "reconciliation_required"
        except ProviderHTTPError as error:
            if error.status < 500:
                submission.update({"status": "rejected", "http_status": error.status, "provider_error": scrub_account(error.detail)})
            else:
                submission["status"] = "reconciliation_required"
    if submission["status"] == "reconciliation_required":
        try:
            row = client.get_job(job_name)
        except ProviderError:
            submission.update({"status": "unresolved", "retry_forbidden": True})
        else:
            submission.update({"status": "reconciled", "stored_job_name": job_name, "live_submitted": True, "job": row})
    artifact = {
        "schema_version": 1,
        "run_id": read_json(audit_dir / "target_audit.json")["run_id"],
        "generated_at": utc_now(),
        "approval_id": approval["approval_id"],
        "variant_id": variant_id,
        "request_digest": digest,
        "normalized_settings_redacted": scrub_account(normalized),
        "submission": submission,
        "live_submitted": submission["live_submitted"],
        "starting_ledger": before,
        "cap": cap,
        "combined_cap": approval["total_cap_all_variants"],
    }
    if submission["status"] in {"rejected", "unresolved"}:
        artifact["ending_ledger"] = ledger_snapshots(client)
        write_json(output_dir / "provider_live_variant.json", artifact)
        return artifact

    stored_name = submission["stored_job_name"]
    parent = poll_job(client, stored_name)
    related = related_jobs(client, stored_name)
    terminal_rows = {}
    for name in related:
        terminal_rows[name] = poll_job(client, name) if terminal_status(related[name]) not in {"Complete", "Stopped", "Failed", "Deleted", "AggregationFailed"} else related[name]
    related = related_jobs(client, stored_name)
    for name in related:
        if name not in terminal_rows:
            terminal_rows[name] = poll_job(client, name)
    compute_jobs = max(1, len(related) - 1)
    inventories = {}
    for name, row in terminal_rows.items():
        if terminal_status(row) == "Complete":
            job_output = output_dir / "jobs" / name.replace("/", "_")
            job_output.mkdir(parents=True, exist_ok=True)
            inventories[name] = download_results(client, name, job_output)
        else:
            inventories[name] = {"status": "not_downloaded_unsuccessful_terminal_state", "files": []}
    after = ledger_snapshots(client)
    artifact.update(
        {
            "terminal_job": parent,
            "related_jobs": list(terminal_rows.values()),
            "related_job_discovery": "batch children plus exact parent-name-prefixed jobs; unlinked verification jobs are unknown",
            "counts": {
                "requests": 1,
                "provider_compute_jobs": compute_jobs,
                "batch_and_verification_children": max(0, compute_jobs - 1),
                "returned_artifacts": sum(len(result.get("files", [])) for result in inventories.values()),
            },
            "cap_status": "within_cap" if compute_jobs <= cap["value"] else "exceeded_unexpectedly_no_further_submissions",
            "timing": {
                "created": parent.get("Created"),
                "started": parent.get("Started"),
                "completed": parent.get("Completed"),
                "queue_seconds": seconds_between(parent.get("Created"), parent.get("Started")),
                "runtime_seconds": seconds_between(parent.get("Started"), parent.get("Completed")),
            },
            "ending_ledger": after,
            "ledger_delta": {
                statistic: {
                    "before": before[statistic].get("reported_total"),
                    "after": after[statistic].get("reported_total"),
                    "delta": (
                        after[statistic]["reported_total"] - before[statistic]["reported_total"]
                        if before[statistic].get("reported_total") is not None and after[statistic].get("reported_total") is not None
                        else None
                    ),
                }
                for statistic in before
            },
            "output_inventories": inventories,
            "live_submitted": True,
        }
    )
    write_json(output_dir / "provider_live_variant.json", artifact)
    return artifact


def main(argv=None):
    parser = argparse.ArgumentParser(prog="stage1.provider.live_variant")
    parser.add_argument("--root", required=True)
    parser.add_argument("--audit-dir", required=True)
    parser.add_argument("--variant", choices=["numdesigns-two", "verify-true"], required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--resume", action="store_true", help="Resume an existing job without submitting again")
    args = parser.parse_args(argv)
    try:
        artifact = run_live_variant(args.root, args.audit_dir, args.variant, args.output_dir, args.resume)
    except Stage1Error as error:
        print(f"live variant: {error}", file=__import__("sys").stderr)
        return 1
    print(
        json.dumps(
            {
                "variant": artifact["variant_id"],
                "submission": artifact["submission"].get("status"),
                "live_submitted": artifact["submission"].get("live_submitted"),
                "terminal_status": terminal_status(artifact.get("terminal_job", artifact["submission"].get("job", {}))),
                "counts": artifact.get("counts"),
                "cap_status": artifact.get("cap_status"),
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
