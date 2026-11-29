import argparse
import copy
import csv
import hashlib
import json
import sys
from pathlib import Path

from stage1.util import sha256_file, utc_now, write_json
from stage2.candidates import attach_sequence_preflight
from stage2.sequence import sequence_preflight
from stage2.source_documents import RealIntegrationError, SourceDocuments, _require
from stage3.result_evaluation import evaluate_candidate


DEFAULT_POLICY = "config/stage3_pilot_policy.json"
DEFAULT_DRAFT = "artifacts/stage2/a5-msa-control/request_draft.json"
DEFAULT_POSE = "artifacts/stage2/a5-pose-review/pose_review.json"
DEFAULT_MSA_REVIEW = "artifacts/stage3/a5-msa-review/a5_msa_review.json"
DEFAULT_RESULT_SUMMARY = "artifacts/stage3/result-review/summary.json"
DEFAULT_TARGET_CONFIG = "artifacts/stage1/audit-e293c149206e3e48/target_hackathon/target_config.json"
DEFAULT_RESIDUE_MAP = "artifacts/stage1/audit-e293c149206e3e48/residue_map.tsv"
DEFAULT_SNAPSHOT = "data/snapshots/5LJY/27fb2599c3cf2959e180b9ebcb727a06a69c6de84e74b6936f06c2aff5ee62c9-5LJY.cif"
ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")


def _digest_text(value):
    return hashlib.sha256(value.encode("ascii")).hexdigest()


def _residue_rows(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return {
            (row["pdb_id"], row["auth_asym_id"], int(row["auth_seq_id"]), row["insertion_code"].strip()): row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["coordinate_status"] == "observed"
        }


def _segment(role, start, end, sequence, retained):
    return {
        "role": role,
        "start": start,
        "end": end,
        "residue_count": end - start + 1,
        "sequence": sequence,
        "retained": retained,
    }


def construct_a5_tag_trim(sequence, a5_mapping):
    chains = a5_mapping["chains"]
    ranges = sorted((name, values) for name, values in chains.items())
    variable_count = sum(values["deposited_residue_count"] for _, values in ranges)
    tag_count = a5_mapping["tag_residue_count"]
    other_count = a5_mapping["other_nonvariable_residue_count"]
    expected_length = variable_count + tag_count + other_count
    _require(len(sequence) == expected_length, "A5 construct length does not match the verified partition")
    _require(set(sequence) <= ALPHABET, "A5 construct contains nonstandard residues")
    tag_start = max(values["predicted_b_end"] for _, values in ranges) + 1
    _require(tag_start + tag_count - 1 == len(sequence), "A5 tag boundary does not match the verified tag count")
    segments = []
    cursor = 1
    for name, values in ranges:
        start = values["predicted_b_start"]
        end = values["predicted_b_end"]
        if start > cursor:
            segments.append(_segment("other_nonvariable", cursor, start - 1, sequence[cursor - 1:start - 1], True))
        segments.append(_segment(name + "_variable_domain", start, end, sequence[start - 1:end], True))
        cursor = end + 1
    if cursor < tag_start:
        segments.append(_segment("other_nonvariable", cursor, tag_start - 1, sequence[cursor - 1:tag_start - 1], True))
    removed = _segment("purification_or_cloning_tag", tag_start, len(sequence), sequence[tag_start - 1:], False)
    retained = list(segments)
    _require(sum(item["residue_count"] for item in segments if "variable_domain" in item["role"]) == variable_count, "Variable-domain count mismatch")
    _require(sum(item["residue_count"] for item in segments if item["role"] == "other_nonvariable") == other_count, "Other nonvariable count mismatch")
    trimmed = sequence[:tag_start - 1]
    return {
        "candidate_id": "a5_tag_trim_v1",
        "parent_construct": "deposited_A5_scFv_5LJY",
        "evidence_status": "computed_provisional",
        "sequence": trimmed,
        "sequence_sha256": _digest_text(trimmed),
        "source_sequence_sha256": _digest_text(sequence),
        "length": len(trimmed),
        "source_length": len(sequence),
        "bare_single_chain": True,
        "standard_alphabet": True,
        "purification_tag_removed": True,
        "variable_domain_sequence_preserved": True,
        "expected_variable_residue_count": variable_count,
        "sequence_segments": retained,
        "removed_segments": [removed],
        "caveats": [
            "Tag removal is a sequence edit, not a folding, expression, binding, or novelty result.",
            "The 22 other nonvariable residues were retained because their structural roles require separate review.",
            "A5 stabilisation and the purified assay conformation remain unknown.",
        ],
    }


def _a5_role(position, ranges):
    for name, values in ranges:
        if values["predicted_b_start"] <= position <= values["predicted_b_end"]:
            return name + "_variable_domain"
    if position > max(values["predicted_b_end"] for _, values in ranges):
        return "purification_or_cloning_tag"
    return "other_nonvariable"


def _contact_map(pose, pose_path, pose_digest, residue_rows):
    chains = pose["metrics"]["a5_mapping"]["chains"]
    ranges = sorted((name, values) for name, values in chains.items())
    pairs = []
    for cutoff in sorted(pose["metrics"]["contact_pairs"], key=float):
        for item in pose["metrics"]["contact_pairs"][cutoff]:
            position = item["predicted_b_position"]
            role = _a5_role(position, ranges)
            gc_position = item["gc_position"]
            row = residue_rows[("5LJY", "A", gc_position, "")]
            pairs.append({
                "gc_position": gc_position,
                "uniprot_position": int(row["uniprot_position"]),
                "gc_author_seq_id": row["auth_seq_id"],
                "gc_residue_name": row["expected_residue"],
                "a5_chain": item["a5_chain"],
                "a5_residue": item["a5_residue"],
                "a5_insertion_code": item["a5_insertion_code"],
                "a5_variable_domain": role.endswith("_variable_domain"),
                "purification_or_cloning_tag": role == "purification_or_cloning_tag",
                "a5_role": role,
                "predicted_b_position": position,
                "deposited_distance_angstrom": item["deposited_distance_angstrom"],
                "predicted_distance_angstrom": item["predicted_distance_angstrom"],
                "contact_cutoff_angstrom": float(cutoff),
                "source_path": pose_path.as_posix(),
                "source_sha256": pose_digest,
            })
    source_counts = pose["metrics"]["footprint"]
    groups = {
        "full_construct": "full_construct",
        "a5_variable_domains": "a5_variable_domains",
        "other_nonvariable": "other_nonvariable_residues",
        "purification_or_cloning_tag": "purification_tags_after_light_domain",
    }
    counts = {}
    for group, source_group in groups.items():
        values = source_counts[source_group]
        counts[group] = {
            "within_5_angstrom": values["within_5_angstrom"],
            "within_10_angstrom": values["within_10_angstrom"],
        }
        for cutoff in (5, 10):
            observed = sum(item["nearest_distance_angstrom"][source_group] <= cutoff for item in source_counts["residues"])
            _require(observed == values["within_%d_angstrom" % cutoff], "Pose footprint count is internally inconsistent: " + group)
    return {
        "schema_version": 1,
        "evidence_status": "computed_provisional",
        "pair_scope": "Deposited A5 contact pairs only; not a complete predicted-contact matrix",
        "footprint_scope": "Predicted full-construct footprint reused directly from the pose review",
        "pair_count": len(pairs),
        "pairs": pairs,
        "footprint_partition": counts,
        "footprint_residues": copy.deepcopy(source_counts["residues"]),
        "footprint_partition_verified_against_pose_review": True,
    }


def _deposited_geometry(contact_map, hotspots):
    metrics = []
    for position in hotspots:
        pairs = [
            item for item in contact_map["pairs"]
            if item["gc_position"] == position
            and item["contact_cutoff_angstrom"] == 5.0
            and item["a5_variable_domain"]
        ]
        _require(pairs, "Selected A5 hotspot lacks a deposited variable-domain contact: " + str(position))
        metrics.append({
            "position": position,
            "nearest_distance_angstrom": min(item["deposited_distance_angstrom"] for item in pairs),
            "is_purification_or_cloning_tag": False,
            "source": "deposited_5LJY_A5_variable_domain_contact",
        })
    return metrics


def build_reference_package(root, output_dir, policy_path=DEFAULT_POLICY, a5_draft_path=DEFAULT_DRAFT, pose_path=DEFAULT_POSE, msa_review_path=DEFAULT_MSA_REVIEW, result_summary_path=DEFAULT_RESULT_SUMMARY, target_config_path=DEFAULT_TARGET_CONFIG, residue_map_path=DEFAULT_RESIDUE_MAP, snapshot_path=DEFAULT_SNAPSHOT):
    root = Path(root)
    output_dir = Path(output_dir)
    policy_path = Path(policy_path)
    a5_draft_path = Path(a5_draft_path)
    pose_path = Path(pose_path)
    msa_review_path = Path(msa_review_path)
    result_summary_path = Path(result_summary_path)
    target_config_path = Path(target_config_path)
    residue_map_path = Path(residue_map_path)
    snapshot_path = Path(snapshot_path)
    source = SourceDocuments(root)
    policy = source.load(policy_path)
    draft = source.load(a5_draft_path)
    pose = source.load(pose_path)
    source.load(msa_review_path)
    result_summary = source.load(result_summary_path)
    target_config = source.load(target_config_path)
    source.register_file(residue_map_path, target_config["input_provenance"]["residue_map_sha256"])
    source.register_file(snapshot_path, "27fb2599c3cf2959e180b9ebcb727a06a69c6de84e74b6936f06c2aff5ee62c9")
    target_path = Path(target_config_path).parent / target_config["target_file"]
    source.register_file(target_path, target_config["target_sha256"])
    _require(policy["status"] == "frozen", "Stage 3 policy is not frozen")
    _require(target_config["target_sha256"] == policy["scope"]["target_sha256"], "A5 reference target digest mismatch")
    sequence = draft["settings"]["sequence"].rsplit(":", 1)[-1]
    construct = construct_a5_tag_trim(sequence, pose["metrics"]["a5_mapping"])
    contact_map = _contact_map(pose, pose_path, source.digests[Path(pose_path).as_posix()], _residue_rows(root / residue_map_path))

    output_dir.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": 1,
        "created_utc": utc_now(),
        "source_snapshot": {
            "path": Path(snapshot_path).as_posix(),
            "sha256": source.digests[Path(snapshot_path).as_posix()],
        },
        "target": {
            "path": target_path.as_posix(),
            "sha256": target_config["target_sha256"],
            "chain": "A",
            "evidence_status": "computed_provisional",
        },
        "residue_map": {
            "path": Path(residue_map_path).as_posix(),
            "sha256": source.digests[Path(residue_map_path).as_posix()],
        },
        "contact_sources": {
            "pose_review": {"path": Path(pose_path).as_posix(), "sha256": source.digests[Path(pose_path).as_posix()]},
            "msa_review": {"path": Path(msa_review_path).as_posix(), "sha256": source.digests[Path(msa_review_path).as_posix()]},
            "a5_construct_draft": {"path": Path(a5_draft_path).as_posix(), "sha256": source.digests[Path(a5_draft_path).as_posix()]},
        },
        "policy": {"path": Path(policy_path).as_posix(), "sha256": source.digests[Path(policy_path).as_posix()]},
        "source_unchanged": True,
    }
    candidate = dict(construct)
    site = policy["scope"]["sites"]["A5_contacts_4.5_connected_exposed_6"]
    candidate.update({
        "target": {
            "sha256": policy["scope"]["target_sha256"],
            "chain": "A",
            "site_id": "A5_contacts_4.5_connected_exposed_6",
            "hotspots": list(site["hotspots"]),
            "hotspots_present_with_observed_coordinates": True,
        },
        "provenance": {
            "run_id": "stage3-a5-reference",
            "source_path": Path(a5_draft_path).as_posix(),
            "input_sha256": construct["source_sequence_sha256"],
            "output_sha256": construct["sequence_sha256"],
            "pose_review_path": Path(pose_path).as_posix(),
            "pose_review_sha256": source.digests[Path(pose_path).as_posix()],
        },
        "provider": {"used": False},
        "parent_experimental_evidence": {
            "pdb_id": "5LJY",
            "interface": "Deposited Gc-A5 scFv complex",
            "scope": "The parental A5 interface is experimentally observed; the tag-trimmed sequence is a computed derivative and is not independently validated by that observation.",
        },
        "work_completed": "Removed exactly the recorded C-terminal 39 purification-tag residues from the deposited A5 scFv sequence and mapped the parental deposited variable-domain contact geometry; no new model or provider job was run.",
        "unknowns": [
            "Tag-trimmed folding, expression, binding, specificity, and novelty remain unknown.",
            "The purified assay conformation and glycan occupancy remain unknown.",
        ],
        "metrics": {
            "backbone_group": "a5_reference",
            "hotspots": _deposited_geometry(contact_map, site["hotspots"]),
            "target_core_ca_rmsd_angstrom": 0.0,
            "target_drift_scope": "Self-comparison of the deposited Gc target to itself; not a prediction or assay-conformation check.",
        },
        "evaluations": {},
    })
    candidate = attach_sequence_preflight(candidate, sequence_preflight(candidate["sequence"]))
    evaluation = evaluate_candidate(candidate, policy)
    gates = {
        "schema_version": 1,
        "integrity_hard_stops": copy.deepcopy(policy["integrity_hard_stops"]),
        "pilot_shortlist_gates": copy.deepcopy(policy["pilot_shortlist_gates"]),
        "submission_recommendation_gates": copy.deepcopy(policy["submission_recommendation_gates"]),
        "a5_reference_rules": {
            "direct_target_aligned_rmsd_not_replaced_by_domain_fit": True,
            "tag_contacts_do_not_count_toward_epitope": True,
            "contact_recovery_cutoffs_angstrom": [4.0, 4.5, 5.0],
            "footprint_partition_verified": contact_map["footprint_partition"],
        },
    }
    metrics_schema = {
        "schema_version": 1,
        "required_candidate_fields": policy["record_contract"]["required_candidate_fields"],
        "required_provenance_fields": policy["record_contract"]["required_provenance_fields"],
        "required_caveat_fields": policy["caveat_ledger"]["required_fields"],
        "a5_reference_fields": {
            "target_aligned_pose_rmsd_angstrom": "Direct target-aligned pose difference, not a separate domain fit",
            "deposited_contact_pairs_recovered": "Counts at 4.0, 4.5, and 5.0 angstrom with tag and variable-domain partitions",
            "variable_domain_footprint_coverage": "Fraction of mapped Gc footprint residues contacted by A5 variable domains",
            "tag_footprint_coverage": "Fraction of mapped Gc footprint residues contacted by purification tags",
            "tag_only_decoy_result": "Control result for tag-only contact artifacts",
            "tag_removal_verification": "Exact retained and removed sequence segments and digests"
        }
    }
    write_json(output_dir / "source_manifest.json", manifest)
    write_json(output_dir / "a5_construct_candidates.json", {"schema_version": 1, "candidates": [candidate]})
    write_json(output_dir / "contact_map.json", contact_map)
    write_json(output_dir / "geometry_gates.json", gates)
    write_json(output_dir / "evaluation_metrics.schema.json", metrics_schema)
    write_json(output_dir / "a5_construct_evaluation.json", evaluation)
    source.assert_unchanged()
    summary = {
        "schema_version": 1,
        "created_utc": utc_now(),
        "status": "reference_package_complete_a5_candidate_hold_for_evidence",
        "evidence_status": "computed_provisional",
        "source_unchanged": True,
        "source_digests": dict(sorted(source.digests.items())),
        "candidate": {
            "candidate_id": candidate["candidate_id"],
            "length": candidate["length"],
            "sequence_sha256": candidate["sequence_sha256"],
            "expected_variable_residue_count": candidate["expected_variable_residue_count"],
            "removed_tag_residue_count": 39,
            "tier": evaluation["tier"],
            "submission_recommended": evaluation["submission_recommended"],
            "export_authorized": evaluation["export_authorized"],
            "intended_hotspot_direct_contacts": evaluation["intended_hotspot_direct_contacts"],
            "missing_metrics": evaluation["missing_metrics"],
            "weak_checks": evaluation["weak_checks"],
        },
        "current_boltzgen_result": {
            "candidate_count": result_summary["candidate_count"],
            "tier_counts": result_summary["tier_counts"],
            "independent_validation_ready_candidate_ids": result_summary["independent_validation_ready_candidate_ids"],
        },
        "outputs": {},
        "new_provider_jobs_requested": False,
        "submission_csv_created": False,
        "limitations": [
            "Tag removal is a sequence edit and does not establish folding, expression, binding, or novelty.",
            "No independent fold or interface prediction was run for the tag-trimmed candidate.",
            "The current 20 BoltzGen candidates remain subject to their existing no-promotion decision.",
            "Chai is not a sole finalist validator and repeated Chai controls were not run.",
        ],
    }
    for name in ("source_manifest.json", "a5_construct_candidates.json", "contact_map.json", "geometry_gates.json", "evaluation_metrics.schema.json", "a5_construct_evaluation.json"):
        path = output_dir / name
        summary["outputs"][name] = {"path": str(path), "sha256": sha256_file(path)}
    write_json(output_dir / "integration_summary.json", summary)
    source.assert_unchanged()
    return summary


def parser():
    result = argparse.ArgumentParser(prog="stage3.a5_reference", description="Build the offline A5 reference package from existing verified analyses")
    result.add_argument("--root", default=".")
    result.add_argument("--output-dir", required=True)
    result.add_argument("--policy", default=DEFAULT_POLICY)
    result.add_argument("--a5-draft", default=DEFAULT_DRAFT)
    result.add_argument("--pose-review", default=DEFAULT_POSE)
    result.add_argument("--msa-review", default=DEFAULT_MSA_REVIEW)
    result.add_argument("--result-summary", default=DEFAULT_RESULT_SUMMARY)
    result.add_argument("--target-config", default=DEFAULT_TARGET_CONFIG)
    result.add_argument("--residue-map", default=DEFAULT_RESIDUE_MAP)
    result.add_argument("--snapshot", default=DEFAULT_SNAPSHOT)
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        summary = build_reference_package(
            args.root,
            args.output_dir,
            args.policy,
            args.a5_draft,
            args.pose_review,
            args.msa_review,
            args.result_summary,
            args.target_config,
            args.residue_map,
            args.snapshot,
        )
    except (RealIntegrationError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage3.a5_reference: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
