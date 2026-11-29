import argparse
import json
import sys
from pathlib import Path

from Bio.PDB import PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from stage1.util import atomic_write, read_json, sha256_bytes, sha256_file, utc_now, write_json
from stage2.source_documents import RealIntegrationError, SourceDocuments, _require
from stage3.a5_reference import construct_a5_tag_trim
from stage3.pilot import _connected


DEFAULT_TARGET_CONFIG = "artifacts/stage1/audit-e293c149206e3e48/target_hackathon/target_config.json"
DEFAULT_PATCH_METRICS = "artifacts/stage1/audit-e293c149206e3e48/structure_release/patch_metrics.json"
DEFAULT_SITE_EVIDENCE = "artifacts/stage1/audit-e293c149206e3e48/site_evidence.json"
DEFAULT_POSE = "artifacts/stage2/a5-pose-review/pose_review.json"
DEFAULT_A5_DRAFT = "artifacts/stage2/a5-msa-control/request_draft.json"
DEFAULT_SNAPSHOT = "data/snapshots/5LJY/27fb2599c3cf2959e180b9ebcb727a06a69c6de84e74b6936f06c2aff5ee62c9-5LJY.cif"
OLD_HOTSPOTS = (234, 235, 237)
NEW_HOTSPOTS = (245, 246, 247, 248)


def _disulfides(snapshot_path):
    data = MMCIF2Dict(str(snapshot_path))
    records = []
    for index, connection_id in enumerate(data.get("_struct_conn.id", [])):
        if data["_struct_conn.conn_type_id"][index] != "disulf":
            continue
        record = {
            "id": connection_id,
            "first": {
                "chain": data["_struct_conn.ptnr1_auth_asym_id"][index],
                "residue": int(data["_struct_conn.ptnr1_auth_seq_id"][index]),
                "residue_name": data["_struct_conn.ptnr1_auth_comp_id"][index],
                "atom": data["_struct_conn.ptnr1_label_atom_id"][index],
            },
            "second": {
                "chain": data["_struct_conn.ptnr2_auth_asym_id"][index],
                "residue": int(data["_struct_conn.ptnr2_auth_seq_id"][index]),
                "residue_name": data["_struct_conn.ptnr2_auth_comp_id"][index],
                "atom": data["_struct_conn.ptnr2_label_atom_id"][index],
            },
            "distance_angstrom": float(data["_struct_conn.pdbx_dist_value"][index]),
        }
        if all(record[side]["chain"] == "A" for side in ("first", "second")):
            records.append(record)
    return records


def _ssbond_line(serial, record):
    first, second = record["first"], record["second"]
    return (
        f"SSBOND {serial:3d} {first['residue_name']:>3} {first['chain']:1} {first['residue']:4d}   "
        f"{second['residue_name']:>3} {second['chain']:1} {second['residue']:4d}"
        f"                          {record['distance_angstrom']:6.2f}"
    )


def _target_with_disulfides(source_text, records):
    lines = source_text.splitlines()
    _require(lines and lines[-1] == "END", "Historical target does not end with END")
    annotations = [_ssbond_line(index, record) for index, record in enumerate(records, 1)]
    _require(all(len(line) <= 80 for line in annotations), "SSBOND annotation exceeds PDB line length")
    return "\n".join(lines[:-1] + annotations + ["END"]) + "\n"


def _patch_for(metrics, patch_id):
    return next(
        item for item in metrics["patches"]
        if item["pdb_id"] == "5LJY" and item["patch_id"] == patch_id
    )


def _site_record(patch, positions, alanine_positions, disulfides):
    residues = {int(item["gc_position"]): item for item in patch["residue_metrics"]}
    _require(set(positions) <= set(residues), "Selected 3D8 residues are absent from patch metrics")
    graph = patch["surface_coherence"]["graphs"]["4.5"]
    _require(_connected(positions, graph["edges"]), "Selected 3D8 residues are not connected at 4.5 angstrom")
    residue_records = []
    for position in positions:
        item = residues[position]
        variant = item["policy_evidence"]["cleaned_target"]["model_altloc_variants"][0]
        car = [variant["car"][radius]["car"] for radius in ("100", "400", "960")]
        partners = []
        for record in disulfides:
            if record["first"]["residue"] == position:
                partners.append(record["second"]["residue"])
            if record["second"]["residue"] == position:
                partners.append(record["first"]["residue"])
        _require(item["coordinate_status"] == "observed" and item["ordered_in_selected_model"] is True, "3D8 residue lacks observed ordered coordinates")
        _require(variant["backbone_ordered"] is True and variant["fully_modeled"] is True and not variant["missing_heavy_atoms"], "3D8 residue is not fully modeled")
        _require(all(value >= 0.2 for value in car), "3D8 residue fails the existing exposure heuristic")
        _require(item["nearest_deposited_glycan"]["distance_angstrom"] > 4.5, "3D8 residue has deposited glycan occlusion")
        residue_records.append({
            "gc_position": position,
            "residue_name": item["expected_residue"],
            "observed_coordinates": True,
            "fully_modeled": True,
            "car_100_400_960": car,
            "nearest_deposited_glycan_angstrom": item["nearest_deposited_glycan"]["distance_angstrom"],
            "alanine_scanning_key": position in alanine_positions,
            "disulfide_partners": partners,
        })
    return {
        "hotspots": list(positions),
        "binding_site": {"A": " ".join(str(position) for position in positions)},
        "connected_at_4_5_angstrom": True,
        "alanine_scanning_key_count": sum(item["alanine_scanning_key"] for item in residue_records),
        "minimum_car": min(value for item in residue_records for value in item["car_100_400_960"]),
        "disulfide_annotated_hotspots": [item["gc_position"] for item in residue_records if item["disulfide_partners"]],
        "residues": residue_records,
    }


def _verify_coordinates(path, expected_residue_count):
    structure = PDBParser(QUIET=True).get_structure("reset", path)[0]
    residues = [residue for residue in structure["A"].get_residues() if residue.id[0] == " "]
    _require(len(residues) == expected_residue_count, "Reset target changed the observed residue count")
    return residues


def build_offline_reset(root, output_dir, target_config_path=DEFAULT_TARGET_CONFIG, patch_metrics_path=DEFAULT_PATCH_METRICS, site_evidence_path=DEFAULT_SITE_EVIDENCE, pose_path=DEFAULT_POSE, a5_draft_path=DEFAULT_A5_DRAFT, snapshot_path=DEFAULT_SNAPSHOT):
    root = Path(root)
    output_dir = Path(output_dir)
    source = SourceDocuments(root)
    target_config = source.load(target_config_path)
    metrics = source.load(patch_metrics_path)
    evidence = source.load(site_evidence_path)
    pose = source.load(pose_path)
    draft = source.load(a5_draft_path)
    source.register_file(snapshot_path, target_config["source_sha256"])
    old_target_path = Path(target_config_path).parent / target_config["target_file"]
    source.register_file(old_target_path, target_config["target_sha256"])
    _require(target_config["round_trip_validation"]["residue_model_count"] == 374, "Unexpected observed target construct")

    disulfides = _disulfides(root / snapshot_path)
    _require(len(disulfides) == 10, "Unexpected Gc disulfide record count")
    alanine_claim = next(item for item in evidence["claims"] if item["id"] == "3D8_key_residues")
    alanine_positions = {int(item["gc_position"]) for item in alanine_claim["positions"]}
    patch = _patch_for(metrics, "3D8_mapped_peptide")
    old_site = _site_record(patch, OLD_HOTSPOTS, alanine_positions, disulfides)
    new_site = _site_record(patch, NEW_HOTSPOTS, alanine_positions, disulfides)
    _require(new_site["alanine_scanning_key_count"] == 4 and not new_site["disulfide_annotated_hotspots"], "Reset 3D8 site does not resolve the declared evidence problems")
    _require(new_site["minimum_car"] > old_site["minimum_car"], "Reset 3D8 site is not more exposed by the existing metric")

    output_dir.mkdir(parents=True, exist_ok=True)
    old_text = (root / old_target_path).read_text(encoding="ascii")
    new_text = _target_with_disulfides(old_text, disulfides)
    _require([line for line in old_text.splitlines() if line.startswith(("ATOM", "HETATM"))] == [line for line in new_text.splitlines() if line.startswith(("ATOM", "HETATM"))], "Reset target changed atom records")
    new_target_path = output_dir / "target_5LJY_gc_disulfide_aware.pdb"
    atomic_write(new_target_path, new_text)
    residues = _verify_coordinates(new_target_path, 374)
    observed_ids = {residue.id[1] for residue in residues}
    for record in disulfides:
        for side in ("first", "second"):
            residue = next(item for item in residues if item.id[1] == record[side]["residue"])
            _require(record[side]["atom"] in residue, "Disulfide atom is absent from reset target")
            _require(record[side]["residue"] in observed_ids, "Disulfide residue is absent from reset target")

    target_sha256 = sha256_file(new_target_path)
    _require(target_sha256 != target_config["target_sha256"], "Annotation-only reset did not change target digest")
    full_sequence = draft["settings"]["sequence"].split(":", 1)[0]
    _require(len(full_sequence) == 457, "Full Gc reference sequence length mismatch")
    a5 = construct_a5_tag_trim(draft["settings"]["sequence"].rsplit(":", 1)[-1], pose["metrics"]["a5_mapping"])

    reset = {
        "schema_version": 1,
        "created_utc": utc_now(),
        "status": "offline_target_reset_ready_for_review_no_generation_authorized",
        "evidence_status": "computed_provisional",
        "selected_site": "3D8_alanine_connected_245_248",
        "selection_rationale": "The reset patch contains four published alanine-scanning residues, passes the existing coordinate, exposure, connectivity, and deposited-glycan checks, and has no selected disulfide-annotated cysteine. This is a stronger exploratory hypothesis, not an observed atomic 3D8 contact map or proof of binding.",
        "supersedes_for_future_canaries": {
            "site": "3D8_connected_234_235_237",
            "reason": "The historical patch optimized graph connectivity but included two residues without alanine-scanning support and C237, which is disulfide-bonded to C103.",
            "historical_artifacts_preserved": True,
        },
        "site_comparison": {
            "historical_234_235_237": old_site,
            "reset_245_246_247_248": new_site,
        },
        "target": {
            "path": new_target_path.as_posix(),
            "sha256": target_sha256,
            "chain": "A",
            "observed_residue_count": 374,
            "full_reference_sequence_length": 457,
            "full_reference_sequence_sha256": sha256_bytes(full_sequence.encode("ascii")),
            "missing_coordinates_rebuilt": False,
            "atom_records_unchanged": True,
            "disulfide_records_restored": len(disulfides),
            "source_target": {"path": old_target_path.as_posix(), "sha256": target_config["target_sha256"]},
        },
        "disulfides": disulfides,
        "persistent_caveats": [
            "The 3D8 evidence remains peptide mapping and alanine scanning, not an observed atomic antibody interface.",
            "Alanine-scanning effects can reflect folding changes as well as contact loss.",
            "The assay conformation, glycan occupancy and reach, and target His-tag placement remain unknown.",
            "This offline reset authorizes no provider submission, generation, candidate promotion, or export.",
        ],
        "source_digests": dict(sorted(source.digests.items())),
        "source_unchanged": True,
        "provider_jobs_created": 0,
    }
    reset_path = output_dir / "target_reset.json"
    write_json(reset_path, reset)
    validation = {
        "schema_version": 1,
        "created_utc": reset["created_utc"],
        "status": "offline_fixed_target_control_draft_not_provider_validated",
        "target": reset["target"],
        "positive_control": {
            "candidate_id": a5["candidate_id"],
            "sequence": a5["sequence"],
            "sequence_sha256": a5["sequence_sha256"],
            "length": a5["length"],
            "removed_tag_residue_count": 39,
            "parent": "Deposited A5 scFv in 5LJY",
        },
        "protocol": {
            "experimental_target_template_required": True,
            "whole_target_folding_from_sequence_required": False,
            "known_a5_pose_template_supplied": False,
            "initial_sample_count": 1,
            "sample_caveat": "One sample is a canary only and cannot calibrate a promotion threshold.",
            "separate_checks": ["target-aligned local contact recovery", "binder placement", "binder-alone fold", "severe interchain clashes"],
            "global_target_rmsd_is_not_interface_evidence": True,
            "purification_tag_contacts_count_toward_epitope": False,
        },
        "provider_request_normalized": False,
        "provider_submission_authorized": False,
        "provider_jobs_created": 0,
        "next_action": "Review this offline contract. Any provider validation or submission requires a current schema, a normalized request, and separate explicit approval with a total cap.",
    }
    validation_path = output_dir / "fixed_target_control_plan.json"
    write_json(validation_path, validation)
    source.assert_unchanged()
    return {
        "status": reset["status"],
        "target_reset": {"path": reset_path.as_posix(), "sha256": sha256_file(reset_path)},
        "fixed_target_control_plan": {"path": validation_path.as_posix(), "sha256": sha256_file(validation_path)},
        "selected_hotspots": list(NEW_HOTSPOTS),
        "target_sha256": target_sha256,
        "provider_jobs_created": 0,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(prog="stage3.offline_reset", description="Build a disulfide-aware offline target reset without provider work")
    parser.add_argument("--root", default=".")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args(argv)
    try:
        summary = build_offline_reset(args.root, args.output_dir)
    except (RealIntegrationError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage3.offline_reset: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
