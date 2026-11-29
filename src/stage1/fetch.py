import urllib.request

from stage1.manifest import record_snapshot
from stage1.util import Stage1Error, read_json


PROVENANCE_HEADERS = ("etag", "last-modified", "content-type", "x-uniprot-release", "x-uniprot-release-date")


def download(url, timeout=60):
    request = urllib.request.Request(url, headers={"User-Agent": "stage1-gc-audit/0.1"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        data = response.read()
        headers = {key.lower(): value for key, value in response.headers.items()}
        return data, {
            "final_url": response.geturl(),
            "status": response.status,
            "provenance_headers": {key: headers[key] for key in PROVENANCE_HEADERS if key in headers},
            "revision_or_release": headers.get("x-uniprot-release") or headers.get("etag"),
        }


def fetch_sources(root, config_path=None, only=None, downloader=download):
    root_config = config_path or f"{root}/config/sources.json"
    config = read_json(root_config)
    selected = list(only or config["sources"])
    unknown = set(selected) - set(config["sources"])
    if unknown:
        raise Stage1Error(f"Unknown sources: {', '.join(sorted(unknown))}")
    snapshots = {}
    for source_id in selected:
        source = config["sources"][source_id]
        data, response = downloader(source["url"])
        if not data:
            raise Stage1Error(f"Empty response for {source_id}")
        if source["kind"] == "mmcif" and not data.lstrip().startswith(b"data_"):
            raise Stage1Error(f"{source_id} is not an mmCIF response")
        if source["kind"] == "fasta" and not data.lstrip().startswith(b">"):
            raise Stage1Error(f"{source_id} is not a FASTA response")
        snapshot, changed = record_snapshot(root, source_id, source, data, response)
        snapshots[source_id] = {"sha256": snapshot["sha256"], "new_snapshot": changed}
    return snapshots
