import argparse
import io
import json
import os
import re
import time
import urllib.error
import urllib.request
import zipfile
from datetime import datetime
from pathlib import Path

from stage1.provider.client import ProviderError, ProviderHTTPError, ProviderTransportError, TamarindClient
from stage1.provider.redact import redact, safe_job
from stage1.util import Stage1Error, atomic_write, canonical_digest, read_json, sha256_bytes, sha256_file, utc_now, write_json


def scrub_account(value):
    if isinstance(value, dict):
        return {key: scrub_account(item) for key, item in value.items()}
    if isinstance(value, list):
        return [scrub_account(item) for item in value]
    if isinstance(value, str):
        return re.sub(r"[^/\s]+@[^/\s]+/", "<account>/", value)
    return value


def usage_snapshot(client, statistic):
    body = client.request("GET", "/usage-statistics", query={"statistic": statistic, "scope": "user"}).json()
    if not isinstance(body, dict):
        return {"response_type": type(body).__name__}
    users = body.get("users", [])
    result = {key: value for key, value in body.items() if key != "users"}
    result["user_count"] = len(users)
    result["users"] = [
        {"total": user.get("total"), "tools": user.get("tools")}
        for user in users
        if isinstance(user, dict)
    ]
    result["reported_total"] = sum(user.get("total", 0) for user in users) if users else None
    return redact(result)


def ledger_snapshots(client):
    return {statistic: usage_snapshot(client, statistic) for statistic in ("weighted_hours", "jobs")}


def terminal_status(row):
    if row.get("Type") == "batch" or row.get("batchStatus") is not None:
        return row.get("batchStatus")
    return row.get("JobStatus")


def poll_job(client, job_name, max_seconds=1800, interval=15):
    deadline = time.monotonic() + max_seconds
    while True:
        for attempt in range(3):
            try:
                row = client.get_job(job_name)
                break
            except ProviderHTTPError as error:
                if error.status != 400 or attempt == 2:
                    raise
                time.sleep(5)
        status = terminal_status(row)
        if status in {"Complete", "Stopped", "Failed", "Deleted", "AggregationFailed"}:
            return row
        if time.monotonic() >= deadline:
            raise ProviderTransportError("Baseline polling reached its local limit; resume lookup without resubmitting")
        time.sleep(interval)


def seconds_between(start, end):
    if not start or not end:
        return None
    try:
        start_time = datetime.fromisoformat(start.replace("Z", "+00:00"))
        end_time = datetime.fromisoformat(end.replace("Z", "+00:00"))
        return int((end_time - start_time).total_seconds())
    except ValueError:
        return None


def download_results(client, job_name, output_dir):
    for _ in range(30):
        response = client.request("POST", "/result", payload={"jobName": job_name})
        if response.status == 202:
            body = response.json()
            if body.get("status") != "preparing":
                raise Stage1Error("Unexpected result-preparation response")
            time.sleep(10)
            continue
        url = response.json()
        if not isinstance(url, str) or not url.startswith("https://"):
            raise Stage1Error("Result endpoint did not return an HTTPS URL")
        with urllib.request.urlopen(url, timeout=120) as download:
            payload = download.read()
        archive_path = output_dir / "results.zip"
        atomic_write(archive_path, payload)
        inventory = []
        with zipfile.ZipFile(io.BytesIO(payload)) as archive:
            for info in archive.infolist():
                if info.is_dir():
                    continue
                inventory.append(
                    {
                        "name": info.filename,
                        "bytes": info.file_size,
                        "compressed_bytes": info.compress_size,
                        "sha256": sha256_bytes(archive.read(info)),
                    }
                )
        return {
            "archive_path": archive_path.as_posix(),
            "archive_sha256": sha256_file(archive_path),
            "archive_bytes": len(payload),
            "files": inventory,
            "signed_url_persisted": False,
        }
    return {"status": "preparing_timeout", "files": [], "signed_url_persisted": False}


def run_live_baseline(root, audit_dir, output_dir):
    root = Path(root)
    audit_dir = Path(audit_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    account_dir = audit_dir / "provider_account"
    approval = read_json(account_dir / "live_approval.json")
    corrected_path = account_dir / "live_request_corrected.json"
    candidate_path = corrected_path if corrected_path.exists() else account_dir / "live_request_candidate.json"
    candidate = read_json(candidate_path)
    config = read_json(root / "config" / "provider_experiments.json")
    client = TamarindClient(config["base_url"], api_key=os.environ.get("TAMARIND_API_KEY"))
    request = config["baseline"]["request"]
    verdict = client.request(
        "POST",
        "/validate-job",
        payload={"type": request["type"], "settings": request["settings"], "jobName": approval["job_name"]},
    ).json()
    if not verdict.get("valid") or verdict.get("unrecognized_settings"):
        raise Stage1Error("Normalized baseline is no longer valid")
    normalized = verdict["normalized"]
    correction = candidate.get("correction", {})
    if correction.get("removed_field"):
        normalized = dict(normalized)
        normalized.pop(correction["removed_field"], None)
    digest = canonical_digest({"type": request["type"], "settings": normalized})
    if not approval.get("approved") or approval["normalized_request_digest"] != digest:
        raise Stage1Error("Normalized request digest differs from the approved baseline")
    if approval["input_sha256"] != candidate["input_sha256"] or approval["input_sha256"] != config["baseline"]["provenance"]["input"]["sha256"]:
        raise Stage1Error("Input digest approval mismatch")
    if approval["job_name"] != candidate["job_name"] or approval.get("variants_authorized"):
        raise Stage1Error("Approval does not match the baseline-only candidate")
    if approval["total_cap"]["value"] != 1 or approval["total_cap"]["units"] != "provider_jobs" or candidate["estimate"]["numJobs"] != 1:
        raise Stage1Error("The approved one-provider-job cap does not match the estimate")
    before = ledger_snapshots(client)
    intent = {
        "approval_id": approval["approval_id"],
        "job_name": approval["job_name"],
        "request_digest": digest,
        "input_sha256": approval["input_sha256"],
        "normalized_settings_redacted": scrub_account(normalized),
        "revalidate_before_resume": True,
        "estimated_provider_jobs": 1,
        "cap": approval["total_cap"],
        "submission_attempts": 1,
        "created_at": utc_now(),
        "starting_ledger": before,
    }
    write_json(output_dir / "submission_intent.json", intent)
    submission = {
        "job_name": approval["job_name"],
        "submission_attempts": 1,
        "live_submitted": False,
        "automatic_retries": 0,
    }
    try:
        stored_name = client.submit_normalized(approval["job_name"], request, normalized)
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
            row = client.get_job(approval["job_name"])
        except ProviderError:
            submission.update({"status": "unresolved", "retry_forbidden": True})
        else:
            submission.update({"status": "reconciled", "stored_job_name": approval["job_name"], "live_submitted": True, "job": row})

    artifact = {
        "schema_version": 1,
        "run_id": read_json(audit_dir / "target_audit.json")["run_id"],
        "generated_at": utc_now(),
        "approval_id": approval["approval_id"],
        "request_digest": digest,
        "input_sha256": approval["input_sha256"],
        "normalized_settings_redacted": scrub_account(normalized),
        "submission": submission,
        "live_submitted": submission["live_submitted"],
        "starting_ledger": before,
        "variants_submitted": 0,
        "cap": approval["total_cap"],
    }
    if submission["status"] in {"rejected", "unresolved"}:
        artifact["ending_ledger"] = ledger_snapshots(client)
        write_json(output_dir / "provider_live_baseline.json", artifact)
        return artifact

    job_name = submission["stored_job_name"]
    row = poll_job(client, job_name)
    children = list(client.iter_jobs(batch=job_name)) if row.get("Type") == "batch" or row.get("batchStatus") is not None else []
    job_rows = [row, *children]
    after = ledger_snapshots(client)
    result = download_results(client, job_name, output_dir) if terminal_status(row) == "Complete" else {"files": [], "status": "not_downloaded_unsuccessful_terminal_state"}
    compute_job_count = len(children) if children else 1
    artifact.update(
        {
            "terminal_job": row,
            "child_jobs": children,
            "counts": {
                "requests": 1,
                "provider_compute_jobs": compute_job_count,
                "provider_job_rows_including_parent": len(job_rows),
                "batch_children": len(children),
                "returned_artifacts": len(result.get("files", [])),
            },
            "cap_status": "within_cap" if compute_job_count <= 1 else "exceeded_unexpectedly_no_further_submissions",
            "timing": {
                "created": row.get("Created"),
                "started": row.get("Started"),
                "completed": row.get("Completed"),
                "queue_seconds": seconds_between(row.get("Created"), row.get("Started")),
                "runtime_seconds": seconds_between(row.get("Started"), row.get("Completed")),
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
            "output_inventory": result,
            "live_submitted": True,
        }
    )
    write_json(output_dir / "provider_live_baseline.json", artifact)
    return artifact


def main(argv=None):
    parser = argparse.ArgumentParser(prog="stage1.provider.live_baseline")
    parser.add_argument("--root", required=True)
    parser.add_argument("--audit-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args(argv)
    try:
        artifact = run_live_baseline(args.root, args.audit_dir, args.output_dir)
    except Stage1Error as error:
        print(f"live baseline: {error}", file=__import__("sys").stderr)
        return 1
    print(
        json.dumps(
            {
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
