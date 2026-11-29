import copy
import csv
from pathlib import Path

from stage1.manifest import verify_sources
from stage1.util import Stage1Error, canonical_digest, read_json, sha256_file, utc_now, write_json


MAPPING_FIELDS = [
    "pdb_id",
    "entity_id",
    "label_asym_id",
    "auth_asym_id",
    "label_seq_id",
    "auth_seq_id",
    "insertion_code",
    "gc_position",
    "uniprot_position",
    "expected_residue",
    "deposited_residue",
    "coordinate_status",
    "discrepancy",
]


def latest_directory(root):
    root = Path(root)
    pointer_path = root / "artifacts" / "stage1" / "latest.json"
    if not pointer_path.exists():
        raise Stage1Error("No Stage 1 audit is available; run audit first")
    pointer = read_json(pointer_path)
    return root / pointer["path"]


def load_residue_map(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def selected_mapping(rows):
    return [{field: row[field] for field in MAPPING_FIELDS} for row in rows]


def run_evidence(root, audit_dir=None):
    root = Path(root)
    audit_dir = Path(audit_dir) if audit_dir else latest_directory(root)
    target_audit = read_json(audit_dir / "target_audit.json")
    rows = load_residue_map(audit_dir / "residue_map.tsv")
    config_path = root / "config" / "site_evidence.json"
    assay_path = root / "config" / "assay_claims.json"
    evidence = read_json(config_path)
    assay_claims = read_json(assay_path)
    accession = target_audit["reference"]["accession"]
    verified = verify_sources(root, [accession])
    if verified[accession].sha256 != target_audit["source_references"][accession]["sha256"]:
        raise Stage1Error("Current reference differs from the audit snapshot; rerun audit first")
    fasta_lines = verified[accession].path.read_text(encoding="utf-8").splitlines()
    full_sequence = "".join(line.strip() for line in fasta_lines if line and not line.startswith(">"))
    reference_start = int(target_audit["reference"]["start"])
    errors = []
    output_claims = []

    for original_claim in evidence["claims"]:
        claim = copy.deepcopy(original_claim)
        for mapped_range in claim.get("ranges", []):
            start = int(mapped_range["start"])
            end = int(mapped_range["end"])
            expected_sequence = mapped_range["expected_sequence"]
            actual_sequence = full_sequence[start - 1 : end]
            if actual_sequence != expected_sequence:
                errors.append(f"{claim['id']} expected {expected_sequence}, reference contains {actual_sequence}")
            expected_gc_start = start - reference_start + 1
            expected_gc_end = end - reference_start + 1
            if mapped_range["gc_start"] != expected_gc_start or mapped_range["gc_end"] != expected_gc_end:
                errors.append(f"{claim['id']} has inconsistent Gc numbering")
            mapped_range["reference_sequence_observed"] = actual_sequence
            mapped_range["structural_mappings"] = selected_mapping(
                [row for row in rows if start <= int(row["uniprot_position"]) <= end]
            )
        for position in claim.get("positions", []):
            uniprot_position = int(position["uniprot_position"])
            expected_residue = position["expected_residue"]
            actual_residue = full_sequence[uniprot_position - 1]
            expected_gc_position = uniprot_position - reference_start + 1
            if actual_residue != expected_residue:
                errors.append(
                    f"{claim['id']} expected {expected_residue}{uniprot_position}, reference contains {actual_residue}"
                )
            if int(position["gc_position"]) != expected_gc_position:
                errors.append(f"{claim['id']} has inconsistent Gc numbering at {uniprot_position}")
            position["reference_residue_observed"] = actual_residue
            position["structural_mappings"] = selected_mapping(
                [row for row in rows if int(row["uniprot_position"]) == uniprot_position]
            )
        output_claims.append(claim)

    output = {
        "schema_version": 1,
        "run_id": target_audit["run_id"],
        "generated_at": utc_now(),
        "status": "fail" if errors else "recorded",
        "mapping_validation": {"errors": errors},
        "site_review": evidence["site_review"],
        "assay_claims": assay_claims["claims"],
        "claims": output_claims,
        "source_references": target_audit["source_references"],
        "config_provenance": {
            "site_evidence_sha256": sha256_file(config_path),
            "assay_claims_sha256": sha256_file(assay_path),
            "claims_digest": canonical_digest(evidence["claims"]),
        },
        "interpretation_limits": [
            "Computed mappings are not a site suitability decision.",
            "A5 complex evidence and 3D8 peptide mapping are different evidence types.",
            "Deposited glycan records do not establish assay glycan occupancy.",
            "No residue-level hotspots were selected.",
        ],
    }
    write_json(audit_dir / "site_evidence.json", output)
    return output, audit_dir
