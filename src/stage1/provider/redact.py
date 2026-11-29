import re
from urllib.parse import urlsplit, urlunsplit


SENSITIVE_NAMES = {
    "authorization",
    "xapikey",
    "apikey",
    "token",
    "secret",
    "signedurl",
    "resulturl",
    "fileurl",
    "credential",
    "credentials",
}

JOB_FIELDS = (
    "JobName",
    "JobStatus",
    "Type",
    "Created",
    "Started",
    "Completed",
    "Batch",
    "WeightedHours",
    "batchStatus",
    "AggregationError",
)

VALIDATION_FIELDS = (
    "valid",
    "normalized",
    "source",
    "job_name",
    "job_name_changed",
    "unrecognized_settings",
    "error",
    "missing_fields",
    "code",
)


def normalized_name(key):
    return re.sub(r"[^a-z0-9]", "", str(key).lower())


def scrub_string(value):
    if "X-Amz-" in value or "Signature=" in value or "sig=" in value.lower():
        return "<redacted-signed-url>"
    return value


def redact(value):
    if isinstance(value, dict):
        output = {}
        for key, item in value.items():
            name = normalized_name(key)
            if name in SENSITIVE_NAMES or name.startswith("xamz") or "authorization" in name:
                output[key] = "<redacted>"
            else:
                output[key] = redact(item)
        return output
    if isinstance(value, list):
        return [redact(item) for item in value]
    if isinstance(value, str):
        return scrub_string(value)
    return value


def allowlist(value, fields):
    return redact({field: value[field] for field in fields if field in value})


def safe_job(row):
    return allowlist(row, JOB_FIELDS)


def safe_validation(verdict):
    return allowlist(verdict, VALIDATION_FIELDS)


def strip_url_query(value):
    parts = urlsplit(value)
    return urlunsplit((parts.scheme, parts.netloc, parts.path, "", ""))
