import argparse
import json
import os
import sys
import urllib.request
from pathlib import Path

from stage1.provider.client import ProviderError, ProviderHTTPError, ProviderTransportError, TamarindClient
from stage1.provider.live_baseline import download_results, ledger_snapshots, poll_job, scrub_account, seconds_between, terminal_status
from stage1.provider.redact import redact
from stage1.util import atomic_write, canonical_digest, sha256_file, utc_now, write_json
from stage2.source_documents import RealIntegrationError, _require
from stage3.pilot import TARGET_FILE, _absent_job, _target_registered


APPROVAL_EVIDENCE = "User explicitly approved exactly the five normalized jobs in package STAGE3-BOLTZGEN-PILOT-001 through the interactive approval question."


def _client():
    return TamarindClient("https://app.tamarind.bio/api", api_key=os.environ.get("TAMARIND_API_KEY"))


def _write_status(output_dir, package, records):
    active = [
        record["job_name"]
        for record in records.values()
        if (record.get("live_submitted") and "terminal_job" not in record)
        or record["submission"].get("status") in {"unresolved", "reconciliation_required"}
    ]
    status = {
        "schema_version": 1,
        "updated_at": utc_now(),
        "package_id": package["package_id"],
        "package_normalized_digest": package["package_normalized_digest"],
        "live_submitted": any(record["live_submitted"] for record in records.values()),
        "active_jobs": active,
        "all_jobs_terminal": not active,
        "submission_attempts": sum(record["submission"]["submission_attempts"] for record in records.values()),
        "automatic_retries": 0,
        "provider_compute_jobs_created": sum(
            record.get("counts", {}).get("provider_compute_jobs", 1)
            for record in records.values() if record["live_submitted"]
        ),
        "candidate_submission_recommended": False,
        "cases": {
            case_id: {
                "job_name": record["job_name"],
                "submission": record["submission"],
                "terminal_status": terminal_status(record.get("terminal_job", {})) if "terminal_job" in record else None,
                "live_record": record["live_record_path"],
                "cap_status": record.get("cap_status"),
                "counts": record.get("counts"),
            }
            for case_id, record in records.items()
        },
    }
    write_json(output_dir / "live_status.json", status)
    return status


def _package_target_file(package):
    target = package.get("target", {})
    if isinstance(target, dict) and target.get("registered_name"):
        return target["registered_name"]
    for case in package.get("cases", []):
        settings = case.get("settings", {})
        for key in ("templateFiles", "targetFile", "pdbFile"):
            value = settings.get(key)
            if isinstance(value, list) and len(value) == 1:
                return value[0].split("/")[-1]
            if isinstance(value, str):
                return value.split("/")[-1]
    return TARGET_FILE


def submit_approved_pilot(root, package_path, output_dir, client=None, approval_evidence=None):
    root = Path(root)
    output_dir = Path(output_dir)
    package_path = Path(package_path)
    package = json.loads((root / package_path).read_text())
    _require(package["approval_ready"] is True, "Package is not approval-ready")
    _require(package["live_submitted"] is False, "Preflight package unexpectedly reports submission")
    client = client or _client()
    starting_ledger = ledger_snapshots(client)
    files = client.request("GET", "/files").json()
    _require(_target_registered(files, _package_target_file(package)), "Approved target file is no longer registered")
    normalized_by_case = {}
    validations = {}
    for case in package["cases"]:
        absent, existing = _absent_job(client, case["job_name"])
        _require(absent, "Approved job name already exists: " + case["job_name"])
        verdict = client.request(
            "POST",
            "/validate-job",
            payload={"type": case["type"], "settings": case["settings"], "jobName": case["job_name"]},
        ).json()
        normalized = verdict.get("normalized") if verdict.get("valid") and not verdict.get("unrecognized_settings") else None
        correction = case.get("correction", {})
        removed_fields = set(correction.get("removed_fields", []))
        if correction.get("removed_field"):
            removed_fields.add(correction["removed_field"])
        if normalized and removed_fields:
            normalized = dict(normalized)
            for field in removed_fields:
                normalized.pop(field, None)
        digest = canonical_digest({"type": case["type"], "settings": normalized}) if normalized else None
        validations[case["case_id"]] = scrub_account(redact(verdict))
        _require(digest == case["normalized_request_digest"], "Normalized digest changed after approval: " + case["case_id"])
        _require(verdict.get("quota", {}).get("requested", 1) == 1, "Approved request expands beyond one provider job: " + case["case_id"])
        normalized_by_case[case["case_id"]] = normalized
    output_dir.mkdir(parents=True, exist_ok=True)
    approval = {
        "schema_version": 1,
        "approval_id": package["package_id"],
        "approved": True,
        "approved_at": utc_now(),
        "approval_evidence": approval_evidence or APPROVAL_EVIDENCE,
        "package_path": package_path.as_posix(),
        "package_sha256": sha256_file(root / package_path),
        "package_normalized_digest": package["package_normalized_digest"],
        "total_cap": package["total_cap"],
        "case_digests": {case["case_id"]: case["normalized_request_digest"] for case in package["cases"]},
        "revalidations": validations,
        "starting_ledger": starting_ledger,
        "live_submitted": False,
        "submission_attempts": 0,
        "automatic_retries": 0,
    }
    write_json(output_dir / "approval.json", approval)
    write_json(output_dir / "revalidation.json", {"created_utc": approval["approved_at"], "validations": validations, "all_digests_match_approval": True})
    records = {}
    for case in package["cases"]:
        normalized = normalized_by_case[case["case_id"]]
        submission = {"job_name": case["job_name"], "submission_attempts": 1, "automatic_retries": 0, "live_submitted": False}
        try:
            stored_name = client.submit_normalized(case["job_name"], case, normalized)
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
                row = client.get_job(case["job_name"])
            except ProviderError:
                submission.update({"status": "unresolved", "retry_forbidden": True})
            else:
                submission.update({"status": "reconciled", "stored_job_name": case["job_name"], "live_submitted": True, "job": row})
        record = {
            "schema_version": 1,
            "case_id": case["case_id"],
            "job_name": case["job_name"],
            "type": case["type"],
            "site_id": case["site_id"],
            "approval_id": package["package_id"],
            "request_digest": case["normalized_request_digest"],
            "input_sha256": case["input_sha256"],
            "normalized_settings_redacted": scrub_account(normalized),
            "cap": case["cap"],
            "cap_status": "within_cap",
            "live_submitted": submission["live_submitted"],
            "submission": submission,
            "generated_at": utc_now(),
            "variants_submitted": 0,
        }
        live_path = output_dir / "cases" / case["case_id"] / "live_record.json"
        record["live_record_path"] = str(live_path)
        write_json(live_path, record)
        records[case["case_id"]] = record
        _write_status(output_dir, package, records)
    approval["live_submitted"] = any(record["live_submitted"] for record in records.values())
    approval["submission_attempts"] = len(records)
    write_json(output_dir / "approval.json", approval)
    return _write_status(output_dir, package, records)


def _download_failure_log(client, job_name, case_dir):
    response = client.request("POST", "/result", payload={"jobName": job_name, "fileName": "output.log"})
    if response.status == 202:
        return {"status": "preparing", "files": [], "signed_url_persisted": False}
    url = response.json()
    _require(isinstance(url, str) and url.startswith("https://"), "Failure-log endpoint did not return an HTTPS URL")
    with urllib.request.urlopen(url, timeout=120) as download:
        payload = download.read()
    path = case_dir / "output.log"
    atomic_write(path, payload)
    from stage1.util import sha256_bytes
    return {
        "archive_path": path.as_posix(),
        "archive_sha256": sha256_file(path),
        "archive_bytes": len(payload),
        "files": [{"name": "output.log", "bytes": len(payload), "sha256": sha256_bytes(payload)}],
        "signed_url_persisted": False,
    }


def _lookup_job_name(client, record):
    stored = record["submission"]["stored_job_name"]
    try:
        client.get_job(stored)
    except ProviderHTTPError as error:
        if error.status != 400 or stored == record["job_name"] or "not found" not in str(error.detail).lower():
            raise
    else:
        return stored
    client.get_job(record["job_name"])
    return record["job_name"]


def resume_pilot(root, package_path, output_dir, max_seconds=7200, interval=30, client=None):
    root = Path(root)
    output_dir = Path(output_dir)
    package_path = Path(package_path)
    package = json.loads((root / package_path).read_text())
    approval = json.loads((output_dir / "approval.json").read_text())
    _require(approval["approved"] is True, "Live pilot is not approved")
    _require(approval["package_normalized_digest"] == package["package_normalized_digest"], "Approval package digest mismatch")
    client = client or _client()
    records = {}
    for case in package["cases"]:
        path = output_dir / "cases" / case["case_id"] / "live_record.json"
        record = json.loads(path.read_text())
        _require(record["request_digest"] == case["normalized_request_digest"], "Live record request digest mismatch: " + case["case_id"])
        record["live_record_path"] = str(path)
        records[case["case_id"]] = record
    for case_id, record in records.items():
        if not record["live_submitted"]:
            continue
        if "terminal_job" not in record:
            job_name = _lookup_job_name(client, record)
            row = poll_job(client, job_name, max_seconds=max_seconds, interval=interval)
            record["terminal_job"] = row
            children = list(client.iter_jobs(batch=job_name)) if row.get("Type") == "batch" or row.get("batchStatus") is not None else []
            record["child_jobs"] = children
            record["counts"] = {
                "requests": 1,
                "provider_compute_jobs": max(1, len(children)),
                "batch_children": len(children),
            }
            record["cap_status"] = "within_cap" if record["counts"]["provider_compute_jobs"] <= record["cap"]["value"] else "exceeded_unexpectedly_no_further_submissions"
            record["lookup_job_name"] = job_name
            case_dir = output_dir / "cases" / case_id
            if terminal_status(row) == "Complete":
                record["output_inventory"] = download_results(client, job_name, case_dir)
            else:
                record["output_inventory"] = _download_failure_log(client, job_name, case_dir)
            record["timing"] = {
                "created": row.get("Created"),
                "started": row.get("Started"),
                "completed": row.get("Completed"),
                "queue_seconds": seconds_between(row.get("Created"), row.get("Started")),
                "runtime_seconds": seconds_between(row.get("Started"), row.get("Completed")),
            }
            record["generated_at"] = utc_now()
            write_json(output_dir / "cases" / case_id / "live_record.json", record)
            _write_status(output_dir, package, records)
    ending = ledger_snapshots(client)
    for record in records.values():
        record["ending_ledger"] = ending
        write_json(output_dir / "cases" / record["case_id"] / "live_record.json", record)
    status = _write_status(output_dir, package, records)
    handoff = {
        "schema_version": 1,
        "created_utc": utc_now(),
        "status": "live_jobs_terminal_review_pending" if status["all_jobs_terminal"] else "live_jobs_active",
        "active_jobs": status["active_jobs"],
        "all_jobs_terminal": status["all_jobs_terminal"],
        "candidate_submission_recommended": False,
        "package": {"path": package_path.as_posix(), "sha256": sha256_file(root / package_path), "package_normalized_digest": package["package_normalized_digest"]},
        "approval": {"path": str(output_dir / "approval.json"), "sha256": sha256_file(output_dir / "approval.json")},
        "cases": status["cases"],
        "current_action": "Verify downloaded archives and apply the frozen Stage 3 shortlist gates. Do not resubmit completed, failed, stopped, or unresolved jobs and do not expand scope.",
        "next_step": "Analyze BoltzGen outputs and the A5 control offline before requesting any independent candidate prediction.",
        "source_unchanged": sha256_file(root / package_path) == approval["package_sha256"],
    }
    write_json(output_dir / "handoff.json", handoff)
    return status


def parser():
    result = argparse.ArgumentParser(prog="stage3.live_pilot", description="Submit only the explicitly approved Stage 3 package or resume its existing jobs")
    subparsers = result.add_subparsers(dest="command", required=True)
    for name in ("submit", "resume"):
        sub = subparsers.add_parser(name)
        sub.add_argument("--root", default=".")
        sub.add_argument("--package", required=True)
        sub.add_argument("--output-dir", required=True)
        if name == "submit":
            sub.add_argument("--approval-evidence")
        if name == "resume":
            sub.add_argument("--max-seconds", type=int, default=7200)
            sub.add_argument("--interval", type=int, default=30)
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        result = submit_approved_pilot(args.root, args.package, args.output_dir, approval_evidence=args.approval_evidence) if args.command == "submit" else resume_pilot(args.root, args.package, args.output_dir, args.max_seconds, args.interval)
    except (RealIntegrationError, ProviderError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage3.live_pilot: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
