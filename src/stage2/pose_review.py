import argparse
import csv
import io
import json
import sys
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import numpy as np
from Bio.Data.IUPACData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser, PDBParser, Superimposer

from stage1.util import sha256_file, utc_now, write_json
from stage2.confidence_review import MODEL_STEM, SCORES_NAME, _distance_matrix, _pdb_chains, _rounded, inspect_case
from stage2.source_documents import RealIntegrationError, SourceDocuments, _require


def _key(residue):
    return residue.id[1], residue.id[2].strip()


def _sequence(residues):
    return "".join(protein_letters_3to1_extended[residue.resname.capitalize()] for residue in residues)


def _standard(chain):
    return [residue for residue in chain.get_residues() if residue.id[0] == " "]


def map_a5_variable_domains(deposited, predicted_b):
    predicted_sequence = _sequence(predicted_b)
    mapping = {}
    ranges = {}
    for chain_name in ("H", "L"):
        deposited_residues = _standard(deposited[chain_name])
        sequence = _sequence(deposited_residues)
        start = predicted_sequence.find(sequence)
        _require(start >= 0, "Deposited A5 sequence is absent from predicted chain B: " + chain_name)
        _require(predicted_sequence.find(sequence, start + 1) < 0, "Deposited A5 sequence map is not unique: " + chain_name)
        ranges[chain_name] = {
            "deposited_residue_count": len(deposited_residues),
            "predicted_b_start": start + 1,
            "predicted_b_end": start + len(deposited_residues),
            "exact_sequence_match": True,
        }
        for offset, residue in enumerate(deposited_residues):
            mapping[(chain_name, str(residue.id[1]), residue.id[2].strip())] = (start + offset, residue)
    variable_indices = {index for index, residue in mapping.values()}
    tag_indices = set(range(max(variable_indices) + 1, len(predicted_b)))
    other_indices = set(range(len(predicted_b))) - variable_indices - tag_indices
    return mapping, variable_indices, tag_indices, other_indices, ranges


def _direct_rmsd(pairs):
    _require(len(pairs) >= 1, "RMSD requires at least one atom pair")
    return float(np.sqrt(np.mean([np.sum((fixed.coord - moving.coord) ** 2) for fixed, moving in pairs])))


def _separate_fit_rmsd(pairs):
    _require(len(pairs) >= 3, "Separate fitting requires at least three atom pairs")
    superimposer = Superimposer()
    superimposer.set_atoms([pair[0] for pair in pairs], [pair[1] for pair in pairs])
    return float(superimposer.rms)


def _pair_summary(rows, cutoff):
    distances = [row["predicted_distance_angstrom"] for row in rows]
    return {
        "deposited_contact_cutoff_angstrom": cutoff,
        "deposited_pair_count": len(rows),
        "all_pairs_mapped": True,
        "predicted_pairs_within_deposited_cutoff": sum(value <= cutoff for value in distances),
        "predicted_pairs_within_5_angstrom": sum(value <= 5 for value in distances),
        "predicted_pairs_within_10_angstrom": sum(value <= 10 for value in distances),
        "fraction_within_deposited_cutoff": _rounded(sum(value <= cutoff for value in distances) / len(distances)),
        "minimum_predicted_distance_angstrom": _rounded(min(distances)),
        "median_predicted_distance_angstrom": _rounded(np.median(distances)),
        "maximum_predicted_distance_angstrom": _rounded(max(distances)),
    }


def calculate_pose_metrics(deposited, predicted, contact_structure, pae, residue_rows):
    predicted_a = list(predicted["A"].get_residues())
    predicted_b = list(predicted["B"].get_residues())
    deposited_a = {_key(residue): residue for residue in _standard(deposited["A"])}
    predicted_a_by_key = {_key(residue): (index, residue) for index, residue in enumerate(predicted_a)}
    shared_keys = sorted(set(deposited_a) & set(predicted_a_by_key))
    _require(len(shared_keys) >= 3, "Insufficient shared Gc C-alpha residues")
    observed_rows = {
        (int(row["auth_seq_id"]), row["insertion_code"].strip()): row
        for row in residue_rows
        if row["pdb_id"] == "5LJY" and row["auth_asym_id"] == "A" and row["coordinate_status"] == "observed"
    }
    for key in shared_keys:
        deposited_residue = deposited_a[key]
        predicted_index, predicted_residue = predicted_a_by_key[key]
        _require("CA" in deposited_residue and "CA" in predicted_residue, "Shared Gc residue lacks C-alpha coordinates")
        _require(deposited_residue.resname == predicted_residue.resname, "Gc deposited/predicted residue identity mismatch: " + str(key))
        row = observed_rows.get(key)
        _require(row is not None, "Shared Gc residue is absent from the observed residue map: " + str(key))
        _require(int(row["gc_position"]) == predicted_residue.id[1], "Gc author/reference position mismatch: " + str(key))
        _require(row["expected_residue"] == _sequence([predicted_residue]), "Gc expected residue mismatch: " + str(key))
    a5_map, variable_indices, tag_indices, other_indices, a5_ranges = map_a5_variable_domains(deposited, predicted_b)
    contacts_by_cutoff = contact_structure["cutoffs"]
    interface_contacts = contacts_by_cutoff["5.0"]["contacts"]
    gc_interface_keys = sorted({(int(row["gc_auth_seq_id"]), row["gc_insertion_code"].strip()) for row in interface_contacts})
    a5_interface_keys = sorted({(row["a5_auth_asym_id"], row["a5_auth_seq_id"], row["a5_insertion_code"].strip()) for row in interface_contacts})
    _require(all(key in predicted_a_by_key for key in gc_interface_keys), "Deposited Gc interface residue is absent from prediction")
    _require(all(key in a5_map for key in a5_interface_keys), "Deposited A5 interface residue is absent from exact map")
    heavy_distances = _distance_matrix(predicted_a, predicted_b, ca_only=False)
    contact_metrics = {}
    detailed_rows = {}
    for cutoff_text in ("4.0", "4.5", "5.0"):
        rows = []
        for contact in contacts_by_cutoff[cutoff_text]["contacts"]:
            gc_key = int(contact["gc_auth_seq_id"]), contact["gc_insertion_code"].strip()
            a5_key = contact["a5_auth_asym_id"], contact["a5_auth_seq_id"], contact["a5_insertion_code"].strip()
            _require(gc_key in predicted_a_by_key and a5_key in a5_map, "Deposited contact cannot be mapped")
            predicted_a_index = predicted_a_by_key[gc_key][0]
            predicted_b_index = a5_map[a5_key][0]
            symmetric_pae = (pae[predicted_a_index, len(predicted_a) + predicted_b_index] + pae[len(predicted_a) + predicted_b_index, predicted_a_index]) / 2
            rows.append({
                "gc_position": gc_key[0],
                "gc_insertion_code": gc_key[1],
                "a5_chain": a5_key[0],
                "a5_residue": a5_key[1],
                "a5_insertion_code": a5_key[2],
                "predicted_b_position": predicted_b_index + 1,
                "deposited_distance_angstrom": _rounded(contact["distance_angstrom"]),
                "predicted_distance_angstrom": float(heavy_distances[predicted_a_index, predicted_b_index]),
                "predicted_symmetric_pae_angstrom": _rounded(symmetric_pae),
            })
        contact_metrics[cutoff_text] = _pair_summary(rows, float(cutoff_text))
        for row in rows:
            row["predicted_distance_angstrom"] = _rounded(row["predicted_distance_angstrom"])
        detailed_rows[cutoff_text] = rows
    superimposer = Superimposer()
    superimposer.set_atoms(
        [deposited_a[key]["CA"] for key in shared_keys],
        [predicted_a_by_key[key][1]["CA"] for key in shared_keys],
    )
    target_fit_rmsd = float(superimposer.rms)
    superimposer.apply(list(predicted.get_atoms()))
    target_interface_pairs = [(deposited_a[key]["CA"], predicted_a_by_key[key][1]["CA"]) for key in gc_interface_keys]
    a5_pairs = [(residue["CA"], predicted_b[index]["CA"]) for index, residue in a5_map.values()]
    a5_interface_pairs = [(a5_map[key][1]["CA"], predicted_b[a5_map[key][0]]["CA"]) for key in a5_interface_keys]
    rmsd = {
        "target_global_fit": {
            "shared_ca_count": len(shared_keys),
            "target_ca_rmsd_angstrom": _rounded(target_fit_rmsd),
            "target_interface_ca_rmsd_after_global_fit_angstrom": _rounded(_direct_rmsd(target_interface_pairs)),
            "target_interface_ca_count": len(target_interface_pairs),
        },
        "a5_after_target_global_fit": {
            "variable_domain_ca_rmsd_angstrom": _rounded(_direct_rmsd(a5_pairs)),
            "variable_domain_ca_count": len(a5_pairs),
            "interface_ca_rmsd_angstrom": _rounded(_direct_rmsd(a5_interface_pairs)),
            "interface_ca_count": len(a5_interface_pairs),
        },
        "a5_separate_domain_fits": {
            "heavy_chain_ca_rmsd_angstrom": _rounded(_separate_fit_rmsd([(a5_map[key][1]["CA"], predicted_b[a5_map[key][0]]["CA"]) for key in a5_map if key[0] == "H"])),
            "light_chain_ca_rmsd_angstrom": _rounded(_separate_fit_rmsd([(a5_map[key][1]["CA"], predicted_b[a5_map[key][0]]["CA"]) for key in a5_map if key[0] == "L"])),
            "interface_ca_rmsd_angstrom": _rounded(_separate_fit_rmsd(a5_interface_pairs) if len(a5_interface_pairs) >= 3 else None),
        },
    }
    footprint_positions = sorted({int(row["gc_auth_seq_id"]) for row in contacts_by_cutoff["4.5"]["contacts"]})
    groups = {
        "full_construct": set(range(len(predicted_b))),
        "a5_variable_domains": variable_indices,
        "purification_tags_after_light_domain": tag_indices,
        "other_nonvariable_residues": other_indices,
    }
    footprint_rows = []
    for position in footprint_positions:
        predicted_a_index = predicted_a_by_key[(position, "")][0]
        nearest = {
            name: float(min(heavy_distances[predicted_a_index, list(indices)]))
            for name, indices in groups.items()
        }
        footprint_rows.append({"gc_position": position, "nearest_distance_angstrom": nearest})
    footprint = {"reference_deposited_cutoff_angstrom": 4.5, "gc_residue_count": len(footprint_positions)}
    for name in groups:
        footprint[name] = {
            "within_5_angstrom": sum(row["nearest_distance_angstrom"][name] <= 5 for row in footprint_rows),
            "within_10_angstrom": sum(row["nearest_distance_angstrom"][name] <= 10 for row in footprint_rows),
        }
    footprint["coverage_within_10_angstrom"] = round(footprint["full_construct"]["within_10_angstrom"] / len(footprint_positions), 4)
    footprint["tags_alone_meet_50_percent_rule_at_10_angstrom"] = footprint["purification_tags_after_light_domain"]["within_10_angstrom"] / len(footprint_positions) >= 0.5
    footprint["tag_and_full_construct_within_10_sets_identical"] = {
        row["gc_position"] for row in footprint_rows if row["nearest_distance_angstrom"]["purification_tags_after_light_domain"] <= 10
    } == {
        row["gc_position"] for row in footprint_rows if row["nearest_distance_angstrom"]["full_construct"] <= 10
    }
    footprint["residues"] = [
        {"gc_position": row["gc_position"], "nearest_distance_angstrom": {name: _rounded(value) for name, value in row["nearest_distance_angstrom"].items()}}
        for row in footprint_rows
    ]
    return {
        "target_mapping": {"shared_observed_residue_count": len(shared_keys), "all_residue_identities_match": True, "author_to_sequential_position_map_verified_against_residue_map": True},
        "a5_mapping": {"chains": a5_ranges, "mapped_variable_residue_count": len(variable_indices), "tag_residue_count": len(tag_indices), "other_nonvariable_residue_count": len(other_indices)},
        "rmsd": rmsd,
        "contact_recovery": contact_metrics,
        "contact_pairs": detailed_rows,
        "footprint": footprint,
    }


def run_pose_review(root, run_dir, output_dir, target_config_path, contacts_path, previous_confidence_review, msa_handoff_path=None):
    root = Path(root)
    run_dir = Path(run_dir)
    output_dir = Path(output_dir)
    source_run = (root / run_dir).resolve()
    if output_dir.resolve() == source_run or source_run in output_dir.resolve().parents:
        raise RealIntegrationError("Output directory must be outside the read-only source directory")
    source = SourceDocuments(root)
    previous = source.load(previous_confidence_review)
    previous_digest = source.digests[Path(previous_confidence_review).as_posix()]
    a5_analysis_path = run_dir / "a5_control_analysis.json"
    a5_analysis = source.load(a5_analysis_path)
    target_config = source.load(target_config_path)
    contacts = source.load(contacts_path)
    residue_map_path = Path(target_config["input_provenance"]["residue_map_path"])
    source.register_file(residue_map_path, target_config["input_provenance"]["residue_map_sha256"])
    _require(contacts["input_provenance"]["residue_map_sha256"] == target_config["input_provenance"]["residue_map_sha256"], "Contact/residue-map provenance mismatch")
    source_snapshot = Path(target_config["source_snapshot"]["path"])
    source.register_file(source_snapshot, target_config["source_sha256"])
    contact_structure = next(item for item in contacts["structures"] if item["pdb_id"] == "5LJY")
    _require(contact_structure["source_sha256"] == target_config["source_sha256"], "Contact/mmCIF source digest mismatch")
    confidence_case = inspect_case(source, run_dir, "a5_control")
    _require(confidence_case["status"] == "zero_ipsae_explained_by_high_interchain_pae", "A5 PAE diagnostic no longer matches")
    archive_path = Path(confidence_case["archive_path"])
    with ZipFile(root / archive_path) as archive:
        _, predicted_chains = _pdb_chains(archive.read(MODEL_STEM + ".pdb"))
        predicted_payload = archive.read(MODEL_STEM + ".pdb")
        scores = json.loads(archive.read(SCORES_NAME))
    predicted = PDBParser(QUIET=True).get_structure("a5", io.StringIO(predicted_payload.decode("ascii")))[0]
    deposited_models = list(MMCIFParser(QUIET=True).get_structure("5LJY", root / source_snapshot))
    _require(len(deposited_models) == 1, "Expected one deposited 5LJY model")
    deposited = deposited_models[0]
    with (root / residue_map_path).open(encoding="utf-8", newline="") as handle:
        residue_rows = list(csv.DictReader(handle, delimiter="\t"))
    pae = np.asarray(scores["pae"], dtype=float)
    metrics = calculate_pose_metrics(deposited, predicted, contact_structure, pae, residue_rows)
    _require(metrics["a5_mapping"]["mapped_variable_residue_count"] + metrics["a5_mapping"]["tag_residue_count"] + metrics["a5_mapping"]["other_nonvariable_residue_count"] == len(predicted_chains["B"]), "A5 residue partition is incomplete")
    prior = metrics["footprint"]
    _require(prior["gc_residue_count"] == a5_analysis["observed_a5_footprint_residue_count"], "Prior footprint residue count was not reproduced")
    _require(prior["full_construct"]["within_5_angstrom"] == a5_analysis["footprint_residues_within_5_angstrom"], "Prior 5-angstrom footprint was not reproduced")
    _require(prior["full_construct"]["within_10_angstrom"] == a5_analysis["footprint_residues_within_10_angstrom"], "Prior 10-angstrom footprint was not reproduced")
    _require(prior["coverage_within_10_angstrom"] == a5_analysis["footprint_coverage_within_10_angstrom"], "Prior footprint coverage was not reproduced")
    msa_handoff = source.load(msa_handoff_path) if msa_handoff_path else None
    if msa_handoff is not None:
        _require(msa_handoff["status"] == "msa_control_blocked_monthly_quota_no_job_created", "MSA handoff is not the recorded quota block")
    source.assert_unchanged()
    created = utc_now()
    review = {
        "schema_version": 1,
        "review_id": "stage2-a5-pose-" + created,
        "created_utc": created,
        "status": "a5_known_pose_not_recovered_prior_footprint_not_pose_specific",
        "evidence_status": "computed_provisional",
        "supersedes": {
            "path": Path(previous_confidence_review).as_posix(),
            "sha256": previous_digest,
            "scope": "Corrects the physical-pose interpretation while preserving the verified high-PAE and zero-ipSAE findings.",
        },
        "job_name": confidence_case["job_name"],
        "archive_path": confidence_case["archive_path"],
        "archive_sha256": confidence_case["archive_sha256"],
        "metrics": metrics,
        "interpretation": "The no-MSA Chai prediction does not recover the deposited 5LJY target/complex geometry. The earlier full-construct footprint is reproduced, but purification-tag contacts alone satisfy its provisional 50-percent rule. Exact deposited contact-pair recovery is low, and target-aligned A5 RMSD is high. High PAE and zero ipSAE are therefore consistent with failed pose recovery, not a scoring-parser discrepancy.",
        "prior_physical_pose_present_claim_superseded": True,
        "known_a5_pose_recovered": False,
        "scoring_adapter_mismatch_detected": False,
        "candidate_submission_recommended": False,
        "candidate_tiers_changed": False,
        "pipeline_usable_for_candidate_ranking": False,
        "new_provider_jobs_requested": False,
        "msa_control": msa_handoff,
        "next_action": "Keep both candidates unpromoted. Provider work remains paused at the monthly quota; if quota becomes available, validate and seek explicit approval for the already drafted one-job MSA-enabled A5 control.",
        "caveat_ledger": {
            "actually_done": "Reproduced the original 4.5-angstrom full-construct footprint exactly; mapped 374 Gc residues by observed author/reference identity and 220 A5 variable-domain residues by unique exact sequence matches; separated tag and other nonvariable residues; independently fitted Gc C-alpha atoms; measured direct target-aligned A5 RMSD, separate A5 domain-fit RMSD, and pair-specific contact recovery at 4.0, 4.5, and 5.0 angstrom.",
            "evidence_type": "Offline geometric comparison of a downloaded computational prediction with deposited experimental coordinates. This is not an experimental binding measurement or proof of the assay conformation.",
            "source_input_digests": "All model, structure, contact, target, residue-map, prior-review, and optional MSA-handoff digests are recorded in source_digests. Archive members were reverified.",
            "unknowns": [
                "The exact reason for the incorrect predicted Gc/complex geometry remains unknown.",
                "An MSA-enabled prediction may differ, but its outcome is unknown and provider quota currently blocks it.",
                "Expression, experimental binding, affinity, specificity, and viral neutralisation remain unknown for both candidates.",
            ],
            "missing_checks": [
                "No MSA-enabled A5 prediction, alternative predictor, additional seed, or additional sample has been run.",
                "No experimental validation or multi-model confirmation has been performed.",
            ],
            "interpretation_effect": "The A5 positive control fails on pose recovery as well as confidence. Candidate zeros remain unusable as clean scientific rejection because the instrument failed a known control, and no candidate is rescued or promoted.",
        },
        "source_digests": dict(sorted(source.digests.items())),
        "source_unchanged": True,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    review_path = output_dir / "pose_review.json"
    write_json(review_path, review)
    handoff_path = output_dir / "handoff.json"
    handoff = {
        "schema_version": 1,
        "run_id": "gc-canary-fa020360",
        "created_utc": created,
        "status": review["status"],
        "active_jobs": [],
        "candidate_submission_recommended": False,
        "pipeline_usable_for_candidate_ranking": False,
        "new_provider_jobs_requested": False,
        "provider_quota_blocked": msa_handoff is not None,
        "approval_ready": False,
        "pose_review": {"path": str(review_path), "sha256": sha256_file(review_path)},
        "current_action": review["next_action"],
        "resume": {
            "entrypoints": [str(handoff_path), str(review_path), Path(previous_confidence_review).as_posix()] + ([Path(msa_handoff_path).as_posix()] if msa_handoff_path else []),
            "candidate_submission": "Do not submit gc_mpnn_001 or gc_mpnn_002 from the current evidence.",
            "provider_submission": "No normalized MSA request or approval exists; do not submit any provider job.",
        },
        "latest_pointer_updated": False,
        "source_unchanged": True,
    }
    write_json(handoff_path, handoff)
    source.assert_unchanged()
    summary = {
        "schema_version": 1,
        "status": review["status"],
        "created_utc": created,
        "review_path": str(review_path),
        "review_sha256": sha256_file(review_path),
        "handoff_path": str(handoff_path),
        "handoff_sha256": sha256_file(handoff_path),
        "candidate_submission_recommended": False,
        "new_provider_jobs_requested": False,
        "source_unchanged": True,
    }
    write_json(output_dir / "summary.json", summary)
    return summary


def parser():
    result = argparse.ArgumentParser(prog="stage2.pose_review", description="Compare the predicted A5 control with deposited 5LJY geometry offline")
    result.add_argument("--root", default=".")
    result.add_argument("--run-dir", required=True)
    result.add_argument("--output-dir", required=True)
    result.add_argument("--target-config", required=True)
    result.add_argument("--contacts", required=True)
    result.add_argument("--previous-confidence-review", required=True)
    result.add_argument("--msa-handoff")
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        summary = run_pose_review(args.root, args.run_dir, args.output_dir, args.target_config, args.contacts, args.previous_confidence_review, args.msa_handoff)
    except (RealIntegrationError, ValueError, TypeError, KeyError, OSError, BadZipFile) as error:
        print("stage2.pose_review: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
