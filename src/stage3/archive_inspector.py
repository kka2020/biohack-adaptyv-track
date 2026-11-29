import hashlib
import stat
from pathlib import Path, PurePosixPath
from zipfile import BadZipFile, ZipFile

from stage1.util import sha256_file


MAX_MEMBERS = 1024
MAX_MEMBER_BYTES = 64 * 1024 * 1024
MAX_TOTAL_BYTES = 256 * 1024 * 1024
MAX_COMPRESSION_RATIO = 200


class ArchiveInspectionError(RuntimeError):
    pass


def _require(condition, message):
    if not condition:
        raise ArchiveInspectionError(message)


def _safe_member_name(name):
    path = PurePosixPath(name)
    _require(name and "\x00" not in name and "\\" not in name, "Unsafe archive member name: " + repr(name))
    _require(not path.is_absolute() and ".." not in path.parts and not path.drive, "Unsafe archive member path: " + name)
    _require(len(name) < 2 or name[1] != ":", "Unsafe archive member path: " + name)
    _require(not name.startswith("./"), "Unsafe archive member path: " + name)


def _expected_by_name(expected_members):
    if expected_members is None:
        return None
    if isinstance(expected_members, dict):
        return expected_members
    result = {}
    for item in expected_members:
        name = item["name"]
        _require(name not in result, "Duplicate expected member name: " + name)
        result[name] = item
    return result


def _inventory_name(name):
    suffix = PurePosixPath(name).suffix.lower()
    if suffix == ".pdb":
        return "structures_pdb"
    if suffix == ".cif":
        return "structures_cif"
    if suffix in {".fa", ".fasta"}:
        return "sequences"
    if suffix == ".json":
        return "json"
    if suffix == ".log":
        return "logs"
    if suffix == ".npz":
        return "numpy"
    if suffix == ".txt":
        return "text"
    return "unclassified"


def inspect_archive(
    path,
    expected_archive_sha256=None,
    expected_members=None,
    max_member_bytes=MAX_MEMBER_BYTES,
    max_total_bytes=MAX_TOTAL_BYTES,
):
    path = Path(path)
    _require(path.is_file(), "Archive does not exist: " + str(path))
    archive_digest = sha256_file(path)
    if expected_archive_sha256 is not None:
        _require(archive_digest == expected_archive_sha256, "Archive digest mismatch: " + str(path))
    expected = _expected_by_name(expected_members)
    members = []
    inventory = {
        "structures_pdb": [],
        "structures_cif": [],
        "sequences": [],
        "json": [],
        "logs": [],
        "numpy": [],
        "text": [],
        "unclassified": [],
    }
    total_bytes = 0
    try:
        with ZipFile(path) as archive:
            infos = archive.infolist()
            _require(len(infos) <= MAX_MEMBERS, "Archive has too many members")
            seen = set()
            seen_normalized = set()
            for info in infos:
                if info.is_dir():
                    continue
                _safe_member_name(info.filename)
                normalized = info.filename.casefold()
                _require(normalized not in seen_normalized, "Duplicate archive member path: " + info.filename)
                seen.add(info.filename)
                seen_normalized.add(normalized)
                _require(not info.flag_bits & 0x1, "Encrypted archive member: " + info.filename)
                mode = info.external_attr >> 16
                _require(stat.S_IFMT(mode) != stat.S_IFLNK, "Archive member is a symlink: " + info.filename)
                _require(info.file_size <= max_member_bytes, "Archive member exceeds size limit: " + info.filename)
                total_bytes += info.file_size
                _require(total_bytes <= max_total_bytes, "Archive exceeds total uncompressed size limit")
                if info.file_size > 1024 * 1024 and info.compress_size:
                    ratio = info.file_size / info.compress_size
                    _require(ratio <= MAX_COMPRESSION_RATIO, "Archive member exceeds compression-ratio limit: " + info.filename)
                if expected is not None:
                    _require(info.filename in expected, "Unexpected archive member: " + info.filename)
                digest = hashlib.sha256()
                with archive.open(info, "r") as handle:
                    for block in iter(lambda: handle.read(1024 * 1024), b""):
                        digest.update(block)
                record = {
                    "name": info.filename,
                    "bytes": info.file_size,
                    "compressed_bytes": info.compress_size,
                    "sha256": digest.hexdigest(),
                }
                if expected is not None:
                    wanted = expected[info.filename]
                    for key, expected_key in (("bytes", "bytes"), ("compressed_bytes", "compressed_bytes"), ("sha256", "sha256")):
                        if key in wanted:
                            _require(record[key] == wanted[key], "Member metadata mismatch: " + info.filename + " " + key)
                members.append(record)
                inventory[_inventory_name(info.filename)].append(info.filename)
            if expected is not None:
                missing = sorted(set(expected) - seen)
                _require(not missing, "Missing archive members: " + ", ".join(missing))
    except ArchiveInspectionError:
        raise
    except (BadZipFile, OSError) as error:
        raise ArchiveInspectionError("Unable to inspect archive: " + str(path) + ": " + str(error)) from error
    unexpected = inventory["unclassified"]
    return {
        "schema_version": 1,
        "status": "verified_with_unclassified_members" if unexpected else "verified",
        "evidence_status": "computed_provisional",
        "source_type": "zip_member_stream_no_extraction",
        "archive_path": str(path),
        "archive_sha256": archive_digest,
        "member_count": len(members),
        "total_uncompressed_bytes": total_bytes,
        "members": members,
        "inventory": inventory,
        "unclassified_members": unexpected,
        "limits": {
            "max_members": MAX_MEMBERS,
            "max_member_bytes": max_member_bytes,
            "max_total_bytes": max_total_bytes,
            "max_compression_ratio": MAX_COMPRESSION_RATIO,
        },
    }
