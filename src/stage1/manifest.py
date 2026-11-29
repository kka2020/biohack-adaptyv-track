from dataclasses import dataclass
from pathlib import Path

from stage1.util import Stage1Error, read_json, sha256_bytes, sha256_file, utc_now, write_json


@dataclass(frozen=True)
class VerifiedSource:
    source_id: str
    kind: str
    path: Path
    sha256: str
    record: dict


def empty_manifest():
    return {"schema_version": 1, "current": {}, "snapshots": []}


def load_manifest(root):
    root = Path(root)
    path = root / "data" / "manifest.json"
    if not path.exists():
        return empty_manifest()
    manifest = read_json(path)
    if manifest.get("schema_version") != 1:
        raise Stage1Error(f"Unsupported manifest schema in {path}")
    return manifest


def record_snapshot(root, source_id, source, data, response):
    root = Path(root)
    digest = sha256_bytes(data)
    filename = f"{digest}-{source['filename']}"
    relative_path = Path("data") / "snapshots" / source_id / filename
    path = root / relative_path
    if path.exists() and sha256_file(path) != digest:
        raise Stage1Error(f"Existing snapshot fails its digest: {path}")
    if not path.exists():
        from stage1.util import atomic_write

        atomic_write(path, data)

    manifest = load_manifest(root)
    retrieved_at = utc_now()
    retrieval = {
        "retrieved_at": retrieved_at,
        "source_url": source["url"],
        "final_url": response.get("final_url", source["url"]),
        "http_status": response.get("status", 200),
        "headers": response.get("provenance_headers", {}),
    }
    snapshot = next(
        (
            item
            for item in manifest["snapshots"]
            if item["source_id"] == source_id and item["sha256"] == digest
        ),
        None,
    )
    changed = snapshot is None
    if snapshot is None:
        snapshot = {
            "source_id": source_id,
            "kind": source["kind"],
            "sha256": digest,
            "bytes": len(data),
            "path": relative_path.as_posix(),
            "retrieved_at": retrieved_at,
            "revision_or_release": response.get("revision_or_release"),
            "retrievals": [],
        }
        manifest["snapshots"].append(snapshot)
    snapshot["last_retrieved_at"] = retrieved_at
    snapshot["retrievals"].append(retrieval)
    manifest["current"][source_id] = digest
    manifest["snapshots"].sort(key=lambda item: (item["source_id"], item["retrieved_at"], item["sha256"]))
    write_json(root / "data" / "manifest.json", manifest)
    return snapshot, changed


def verify_sources(root, required=None):
    root = Path(root)
    manifest = load_manifest(root)
    required = list(required or manifest["current"])
    verified = {}
    for source_id in required:
        digest = manifest["current"].get(source_id)
        if not digest:
            raise Stage1Error(f"No current snapshot for required source {source_id}")
        matches = [
            item
            for item in manifest["snapshots"]
            if item["source_id"] == source_id and item["sha256"] == digest
        ]
        if len(matches) != 1:
            raise Stage1Error(f"Manifest does not uniquely identify {source_id}@{digest}")
        record = matches[0]
        path = root / record["path"]
        if not path.is_file():
            raise Stage1Error(f"Missing cached source: {path}")
        if path.stat().st_size != record["bytes"] or sha256_file(path) != digest:
            raise Stage1Error(f"Digest mismatch for {source_id}: {path}")
        verified[source_id] = VerifiedSource(source_id, record["kind"], path, digest, record)
    return verified


def source_references(verified):
    return {
        source_id: {
            "sha256": source.sha256,
            "path": source.path.as_posix(),
            "retrieved_at": source.record["retrieved_at"],
            "revision_or_release": source.record.get("revision_or_release"),
            "source_url": source.record["retrievals"][-1]["source_url"],
        }
        for source_id, source in verified.items()
    }
