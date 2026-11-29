import json
import tempfile

from stage1.provider.client import (
    LiveApprovalError,
    ProviderHTTPError,
    ProviderTransportError,
    ProviderValidationError,
    TamarindClient,
    submit_with_reconciliation,
)
from stage1.provider.redact import safe_job, safe_validation
from stage1.util import canonical_digest


class ScriptedTransport:
    def __init__(self, steps):
        self.steps = list(steps)
        self.calls = []

    def __call__(self, method, url, headers, payload, timeout):
        self.calls.append({"method": method, "url": url, "payload": payload})
        if not self.steps:
            raise AssertionError("Unexpected mocked request")
        step = self.steps.pop(0)
        if isinstance(step, Exception):
            raise step
        return step


def response(value, status=200, headers=None):
    from stage1.provider.client import ProviderResponse

    body = value if isinstance(value, bytes) else json.dumps(value).encode("utf-8")
    return ProviderResponse(status, body, {key.lower(): item for key, item in (headers or {}).items()})


def check_invalid_validation():
    client = TamarindClient(api_key="mock", transport=ScriptedTransport([response({"valid": False, "error": "bad"})]))
    try:
        client.validate({"type": "esmfold", "settings": {}})
    except ProviderValidationError:
        return
    raise AssertionError("Invalid validation verdict was accepted")


def check_http_failure_status():
    client = TamarindClient(api_key="mock", transport=ScriptedTransport([response({"error": "budget"}, 403)]))
    try:
        client.validate({"type": "esmfold", "settings": {}})
    except ProviderHTTPError as error:
        if error.status == 403:
            return
        raise
    raise AssertionError("HTTP failure was accepted")


def check_rate_limit_retry():
    transport = ScriptedTransport(
        [
            response({"error": "busy"}, 429, {"Retry-After": "0.01"}),
            response({"JobName": "job", "JobStatus": "Complete"}),
        ]
    )
    delays = []
    client = TamarindClient(api_key="mock", transport=transport, sleeper=delays.append)
    row = client.get_job("job")
    if row["JobStatus"] != "Complete" or delays != [0.01]:
        raise AssertionError("Rate-limit retry did not honor Retry-After")


def check_terminal_failure():
    client = TamarindClient(
        api_key="mock", transport=ScriptedTransport([response({"JobName": "job", "JobStatus": "Failed"})])
    )
    if client.poll_job("job", max_seconds=0, interval=0)["JobStatus"] != "Failed":
        raise AssertionError("Terminal failure was not returned")


def check_pagination():
    transport = ScriptedTransport(
        [
            response({"jobs": [{"JobName": "one"}], "startKey": "cursor"}),
            response({"jobs": [{"JobName": "two"}]}),
        ]
    )
    client = TamarindClient(api_key="mock", transport=transport)
    rows = list(client.iter_jobs(batch="batch"))
    if [row["JobName"] for row in rows] != ["one", "two"] or "startKey=cursor" not in transport.calls[1]["url"]:
        raise AssertionError("Pagination did not follow startKey")


def check_submission_reconciliation():
    transport = ScriptedTransport(
        [
            ProviderTransportError("mock timeout"),
            response({"JobName": "job", "JobStatus": "Complete", "WeightedHours": 0.1}),
        ]
    )
    client = TamarindClient(api_key="mock", transport=transport)
    request = {"type": "esmfold", "settings": {"sequence": "ACD"}}
    normalized = request["settings"]
    digest = canonical_digest({"type": request["type"], "settings": normalized})
    with tempfile.TemporaryDirectory() as temporary:
        result = submit_with_reconciliation(
            client,
            request,
            normalized,
            "job",
            digest,
            1.0,
            0.1,
            f"{temporary}/intent.json",
        )
    submissions = [call for call in transport.calls if call["method"] == "POST"]
    if result["status"] != "reconciled" or result["submission_attempts"] != 1 or len(submissions) != 1:
        raise AssertionError("Timeout recovery could duplicate a submission")


def check_redaction():
    row = safe_job(
        {
            "JobName": "safe-job",
            "WeightedHours": 0.1,
            "resultUrl": "https://example.invalid/result?X-Amz-Signature=signed-secret",
            "Settings": {"x-api-key": "api-key-value"},
        }
    )
    serialized = json.dumps(row)
    if "signed-secret" in serialized or "api-key-value" in serialized or "safe-job" not in serialized:
        raise AssertionError("Sensitive provider fields survived allowlisting")


def check_normalized_settings():
    transport = ScriptedTransport(
        [
            response(
                {
                    "valid": True,
                    "normalized": {"task": "Binder Design", "numDesigns": "1", "verify": False},
                    "source": "mock-schema",
                    "unrecognized_settings": [],
                }
            )
        ]
    )
    client = TamarindClient(api_key="mock", transport=transport)
    verdict = client.validate({"type": "rfdiffusion", "settings": {"task": "Binder Design"}})
    normalized = verdict["normalized"]
    if normalized["numDesigns"] != "1" or normalized["verify"] is not False:
        raise AssertionError("Normalized settings and documented defaults were not preserved")


def check_terminal_states():
    for status in ("Complete", "Stopped", "Failed", "Deleted"):
        client = TamarindClient(
            api_key="mock",
            transport=ScriptedTransport([response({"JobName": "job", "JobStatus": status})]),
        )
        if client.poll_job("job", max_seconds=0, interval=0)["JobStatus"] != status:
            raise AssertionError(f"Terminal state was not returned: {status}")


def check_submission_5xx_reconciliation():
    transport = ScriptedTransport(
        [
            response({"error": "mock unavailable"}, 503),
            response({"JobName": "job", "JobStatus": "Running"}),
        ]
    )
    client = TamarindClient(api_key="mock", transport=transport)
    request = {"type": "rfdiffusion", "settings": {"task": "Binder Design", "numDesigns": "1"}}
    normalized = request["settings"]
    digest = canonical_digest({"type": request["type"], "settings": normalized})
    with tempfile.TemporaryDirectory() as temporary:
        result = submit_with_reconciliation(
            client,
            request,
            normalized,
            "job",
            digest,
            1.0,
            0.1,
            f"{temporary}/intent.json",
        )
    submissions = [call for call in transport.calls if call["method"] == "POST"]
    if result["status"] != "reconciled" or not result["retry_forbidden"] or len(submissions) != 1:
        raise AssertionError("5xx recovery did not reconcile exactly one submission attempt")


def check_approval_and_cap_enforcement():
    request = {"type": "rfdiffusion", "settings": {"task": "Binder Design", "numDesigns": "1"}}
    normalized = request["settings"]
    digest = canonical_digest({"type": request["type"], "settings": normalized})
    transport = ScriptedTransport([])
    client = TamarindClient(api_key="mock", transport=transport)
    try:
        with tempfile.TemporaryDirectory() as temporary:
            submit_with_reconciliation(
                client,
                request,
                normalized,
                "job",
                "wrong-digest",
                1.0,
                0.1,
                f"{temporary}/intent.json",
            )
    except LiveApprovalError:
        pass
    else:
        raise AssertionError("A mismatched approved request digest was accepted")
    if transport.calls:
        raise AssertionError("Digest rejection performed a provider request")
    for spend_cap, estimate in ((None, 0.1), (0, 0.1), (0.05, 0.1), (1.0, None)):
        transport = ScriptedTransport([])
        client = TamarindClient(api_key="mock", transport=transport)
        try:
            with tempfile.TemporaryDirectory() as temporary:
                submit_with_reconciliation(
                    client,
                    request,
                    normalized,
                    "job",
                    digest,
                    spend_cap,
                    estimate,
                    f"{temporary}/intent.json",
                )
        except LiveApprovalError:
            pass
        else:
            raise AssertionError("Missing or insufficient approval cap was accepted")
        if transport.calls:
            raise AssertionError("Approval or cap rejection performed a provider request")


def check_validation_redaction():
    verdict = safe_validation(
        {
            "valid": True,
            "normalized": {
                "task": "Binder Design",
                "x-api-key": "api-key-value",
                "resultUrl": "https://example.invalid/result?X-Amz-Signature=signed-secret",
            },
            "authorization": "authorization-value",
        }
    )
    serialized = json.dumps(verdict)
    if any(secret in serialized for secret in ("api-key-value", "signed-secret", "authorization-value")):
        raise AssertionError("Sensitive validation fields survived redaction")
    if verdict["normalized"]["task"] != "Binder Design":
        raise AssertionError("Safe normalized settings were not retained")


CHECKS = {
    "invalid_validation": check_invalid_validation,
    "http_failure_status": check_http_failure_status,
    "rate_limit_retry": check_rate_limit_retry,
    "terminal_failure": check_terminal_failure,
    "terminal_states": check_terminal_states,
    "pagination": check_pagination,
    "normalized_settings": check_normalized_settings,
    "submission_timeout_reconciliation": check_submission_reconciliation,
    "submission_5xx_reconciliation": check_submission_5xx_reconciliation,
    "approval_and_cap_enforcement": check_approval_and_cap_enforcement,
    "signed_url_and_key_redaction": check_redaction,
    "validation_result_redaction": check_validation_redaction,
}


def run_mock_contract_checks():
    results = []
    for name, check in CHECKS.items():
        try:
            check()
        except Exception as error:
            results.append({"name": name, "status": "fail", "evidence_type": "mock", "error": str(error)})
        else:
            results.append({"name": name, "status": "pass", "evidence_type": "mock"})
    return results
