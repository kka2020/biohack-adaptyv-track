import json
import socket
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass

from stage1.provider.redact import redact, safe_job, safe_validation, scrub_string
from stage1.util import Stage1Error, canonical_digest, write_json


class ProviderError(Stage1Error):
    pass


class ProviderHTTPError(ProviderError):
    def __init__(self, method, path, status, detail=None):
        self.status = status
        self.detail = detail
        super().__init__(f"Tamarind {method} {path} returned HTTP {status}")


class ProviderTransportError(ProviderError):
    pass


class ProviderValidationError(ProviderError):
    pass


class LiveApprovalError(ProviderError):
    pass


@dataclass(frozen=True)
class ProviderResponse:
    status: int
    body: bytes
    headers: dict

    def json(self):
        return json.loads(self.body.decode("utf-8"))

    def text(self):
        return self.body.decode("utf-8")


class UrllibTransport:
    def __call__(self, method, url, headers, payload, timeout):
        data = None if payload is None else json.dumps(payload).encode("utf-8")
        request_headers = dict(headers)
        if data is not None:
            request_headers["Content-Type"] = "application/json"
        request = urllib.request.Request(url, data=data, headers=request_headers, method=method)
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return ProviderResponse(
                    response.status,
                    response.read(),
                    {key.lower(): value for key, value in response.headers.items()},
                )
        except urllib.error.HTTPError as error:
            return ProviderResponse(
                error.code,
                error.read(),
                {key.lower(): value for key, value in error.headers.items()},
            )
        except (urllib.error.URLError, socket.timeout, TimeoutError) as error:
            raise ProviderTransportError(f"Tamarind {method} request did not receive a usable response") from error


class TamarindClient:
    def __init__(self, base_url="https://app.tamarind.bio/api", api_key=None, transport=None, sleeper=time.sleep):
        self.base_url = base_url.rstrip("/")
        self.api_key = api_key
        self.transport = transport or UrllibTransport()
        self.sleeper = sleeper

    def request(self, method, path, query=None, payload=None, authenticated=True, retry_rate_limits=2):
        url = path if path.startswith("https://") else self.base_url + "/" + path.lstrip("/")
        if query:
            url += "?" + urllib.parse.urlencode(query)
        headers = {"User-Agent": "stage1-gc-audit/0.1"}
        if authenticated:
            if not self.api_key:
                raise ProviderError("Tamarind account access requires TAMARIND_API_KEY")
            headers["x-api-key"] = self.api_key
        attempts = 0
        while True:
            response = self.transport(method, url, headers, payload, 60)
            if response.status == 429 and attempts < retry_rate_limits:
                attempts += 1
                retry_after = response.headers.get("retry-after", "1")
                try:
                    delay = max(0.0, float(retry_after))
                except ValueError:
                    delay = 1.0
                self.sleeper(delay)
                continue
            if response.status not in (200, 202):
                try:
                    detail = redact(response.json())
                except (ValueError, UnicodeDecodeError):
                    detail = scrub_string(response.text()[:2000])
                raise ProviderHTTPError(method, path, response.status, detail)
            return response

    def public_catalog(self, tool_type):
        root = self.base_url[: -len("/api")] if self.base_url.endswith("/api") else self.base_url
        response = self.request("GET", root + "/tools.json", {"type": tool_type}, authenticated=False)
        catalog = response.json()
        tools = [tool for tool in catalog.get("tools", []) if tool.get("type") == tool_type]
        if len(tools) != 1:
            raise ProviderValidationError(f"Public catalog does not uniquely identify {tool_type}")
        return catalog, tools[0]

    def validate(self, request, job_name=None):
        payload = {"type": request["type"], "settings": request["settings"]}
        if job_name:
            payload["jobName"] = job_name
        verdict = self.request("POST", "/validate-job", payload=payload).json()
        if not verdict.get("valid") or verdict.get("unrecognized_settings"):
            raise ProviderValidationError("Tamarind payload validation failed or reported unrecognized settings")
        return safe_validation(verdict)

    def get_job(self, job_name):
        return safe_job(self.request("GET", "/jobs", {"jobName": job_name}).json())

    def poll_job(self, job_name, max_seconds=3600, interval=30, clock=time.monotonic):
        deadline = clock() + max_seconds
        while True:
            row = self.get_job(job_name)
            if row.get("JobStatus") in {"Complete", "Stopped", "Failed", "Deleted"}:
                return row
            if clock() >= deadline:
                break
            self.sleeper(interval)
        raise ProviderTransportError("Job polling reached its local limit; resume lookup and do not resubmit")

    def iter_jobs(self, **selectors):
        query = {"limit": 1000, **selectors}
        while True:
            page = self.request("GET", "/jobs", query=query).json()
            for row in page.get("jobs", []):
                yield safe_job(row)
            cursor = page.get("startKey")
            if not cursor:
                return
            query["startKey"] = cursor

    def submit_normalized(self, job_name, request, normalized_settings):
        payload = {"jobName": job_name, "type": request["type"], "settings": normalized_settings}
        response = self.request("POST", "/submit-job", payload=payload, retry_rate_limits=0)
        receipt = response.text()
        suffix = " submitted to queue."
        if not receipt.endswith(suffix):
            raise ProviderTransportError("Submission receipt was not recognized; reconcile before any retry")
        return receipt[: -len(suffix)]


def submit_with_reconciliation(
    client,
    request,
    normalized_settings,
    job_name,
    approved_request_digest,
    spend_cap,
    estimated_weighted_hours,
    intent_path,
):
    request_digest = canonical_digest({"type": request["type"], "settings": normalized_settings})
    if approved_request_digest != request_digest:
        raise LiveApprovalError("The approved request digest does not match the normalized request")
    if spend_cap is None or spend_cap <= 0 or estimated_weighted_hours is None:
        raise LiveApprovalError("Live submission requires a positive spend cap and a provider cost estimate")
    if estimated_weighted_hours > spend_cap:
        raise LiveApprovalError("Provider estimate exceeds the approved spend cap")
    write_json(
        intent_path,
        {
            "job_name": job_name,
            "type": request["type"],
            "settings": normalized_settings,
            "request_digest": request_digest,
            "estimated_weighted_hours": estimated_weighted_hours,
            "spend_cap": spend_cap,
            "submission_attempts": 1,
        },
    )
    try:
        stored_name = client.submit_normalized(job_name, request, normalized_settings)
        return {"status": "submitted", "job_name": stored_name, "submission_attempts": 1}
    except (ProviderTransportError, ProviderHTTPError) as error:
        if isinstance(error, ProviderHTTPError) and error.status < 500:
            raise
        try:
            job = client.get_job(job_name)
        except ProviderError:
            return {"status": "unresolved", "job_name": job_name, "submission_attempts": 1, "retry_forbidden": True}
        return {"status": "reconciled", "job_name": job_name, "job": job, "submission_attempts": 1, "retry_forbidden": True}
