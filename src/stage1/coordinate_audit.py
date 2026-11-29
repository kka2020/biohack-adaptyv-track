from collections import defaultdict
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from stage1.manifest import verify_sources
from stage1.mmcif_audit import cif_rows, clean, one_letter, polymer_sequences
from stage1.util import Stage1Error, read_json, sha256_file, write_json


def compare_coordinate_sequences(data):
    expected = polymer_sequences(data)
    atom_rows = [
        row
        for row in cif_rows(data, "_atom_site")
        if clean(row.get("label_seq_id")) and clean(row.get("label_asym_id"))
    ]
    grouped = defaultdict(list)
    for row in atom_rows:
        grouped[row["label_asym_id"]].append(row)
    results = []
    for chain in cif_rows(data, "_struct_asym"):
        entity_id = chain.get("entity_id")
        if entity_id not in expected:
            continue
        expected_rows = expected[entity_id]["rows"]
        expected_by_seq = {row["num"]: row["mon_id"] for row in expected_rows}
        observed_by_seq = defaultdict(list)
        for row in grouped.get(chain["id"], []):
            observed_by_seq[row["label_seq_id"]].append(row)
        mismatches = []
        coordinate_rows = []
        for seq_id in sorted(observed_by_seq, key=int):
            observations = observed_by_seq[seq_id]
            expected_mon = expected_by_seq.get(seq_id)
            label_components = sorted({row["label_comp_id"] for row in observations})
            auth_components = sorted({row["auth_comp_id"] for row in observations})
            entity_ids = sorted({row["label_entity_id"] for row in observations})
            for field, observed in (
                ("label_comp_id", label_components),
                ("auth_comp_id", auth_components),
                ("label_entity_id", entity_ids),
            ):
                expected_value = entity_id if field == "label_entity_id" else expected_mon
                if expected_value is None or observed != [expected_value]:
                    mismatches.append(
                        {
                            "label_asym_id": chain["id"],
                            "label_seq_id": seq_id,
                            "field": field,
                            "expected": expected_value,
                            "observed": observed,
                        }
                    )
            coordinate_mon_id = label_components[0] if len(label_components) == 1 else "/".join(label_components)
            coordinate_rows.append(
                {
                    "label_seq_id": seq_id,
                    "expected_mon_id": expected_mon,
                    "coordinate_mon_id": coordinate_mon_id,
                    "label_comp_ids": label_components,
                    "auth_comp_ids": auth_components,
                    "model_ids": sorted({clean(row.get("pdbx_PDB_model_num")) or "1" for row in observations}),
                    "atom_record_count": len(observations),
                }
            )
        monomer_sequence = [row["coordinate_mon_id"] for row in coordinate_rows]
        results.append(
            {
                "entity_id": entity_id,
                "label_asym_id": chain["id"],
                "deposited_polymer_length": len(expected_rows),
                "coordinate_residue_count": len(coordinate_rows),
                "coordinate_atom_record_count": sum(row["atom_record_count"] for row in coordinate_rows),
                "coordinate_derived_sequence_mon_ids": ":".join(monomer_sequence),
                "coordinate_derived_sequence_one_letter": "".join(one_letter(mon) for mon in monomer_sequence),
                "mismatch_count": len(mismatches),
                "mismatches": mismatches,
                "status": "fail" if mismatches else "pass",
                "coordinate_rows": coordinate_rows,
            }
        )
    return results


def run_coordinate_audit(root, audit_dir):
    root = Path(root)
    audit_dir = Path(audit_dir)
    target_audit = read_json(audit_dir / "target_audit.json")
    required = [source_id for source_id, reference in target_audit["source_references"].items() if reference["path"].endswith(".cif")]
    verified = verify_sources(root, required)
    structures = []
    for source_id in required:
        reference = target_audit["source_references"][source_id]
        if verified[source_id].sha256 != reference["sha256"]:
            raise Stage1Error(f"Current source differs from target audit: {source_id}")
        data = MMCIF2Dict(str(verified[source_id].path))
        structures.append(
            {
                "pdb_id": source_id,
                "source_sha256": reference["sha256"],
                "chains": compare_coordinate_sequences(data),
            }
        )
    mismatch_count = sum(chain["mismatch_count"] for structure in structures for chain in structure["chains"])
    output = {
        "schema_version": 1,
        "audit_run_id": target_audit["run_id"],
        "analysis": "Explicit comparison of deposited polymer-sequence residue identities with coordinate residue identities; coordinate gaps remain covered by target_audit.json and residue_map.tsv",
        "target_audit_sha256": sha256_file(audit_dir / "target_audit.json"),
        "status": "fail" if mismatch_count else "pass",
        "mismatch_count": mismatch_count,
        "structures": structures,
    }
    path = audit_dir / "coordinate_sequence_audit.json"
    write_json(path, output)
    return output, path
