import argparse
import csv
import io
import json
import sys
from pathlib import Path
from zipfile import ZipFile

from Bio.PDB import MMCIFParser, PDBParser, Superimposer

from stage1.util import read_json, sha256_file, utc_now, write_json
from stage2.confidence_review import _distance_matrix
from stage2.pose_review import _direct_rmsd, _separate_fit_rmsd
from stage2.source_documents import RealIntegrationError, SourceDocuments, _require
from stage3.archive_inspector import inspect_archive


DEFAULT_POLICY = "config/stage3_fixed_target_control_policy.json"
DEFAULT_RESIDUE_MAP = "artifacts/stage3/fixed-target-preflight/control_residue_map.tsv"
DEFAULT_CONTACTS = "artifacts/stage3/a5-reference-reset/contact_map.json"
DEFAULT_SNAPSHOT = "data/snapshots/5LJY/27fb2599c3cf2959e180b9ebcb727a06a69c6de84e74b6936f06c2aff5ee62c9-5LJY.cif"
EXPECTED_SNAPSHOT_SHA256 = "27fb2599c3cf2959e180b9ebcb727a06a69c6de84e74b6936f06c2aff5ee62c9"


def _standard(chain):
    return [residue for residue in chain.get_residues() if residue.id[0] == " "]


def _load_residue_map(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _structure(payload, suffix):
    parser = MMCIFParser(QUIET=True) if suffix == ".cif" else PDBParser(QUIET=True)
    models = list(parser.get_structure("prediction", io.StringIO(payload.decode("utf-8"))))
    _require(len(models) == 1, "Expected one predicted model")
    return models[0]


def _predicted_member(archive, inventory):
    names = inventory["inventory"]["structures_cif"] + inventory["inventory"]["structures_pdb"]
    excluded = ("template", "input", "target")
    candidates = [name for name in names if not any(token in Path(name).stem.lower() for token in excluded)]
    best = [name for name in candidates if "best" in Path(name).stem.lower()]
    if len(best) == 1:
        return best[0]
    _require(len(candidates) == 1, "Expected one unambiguous predicted structure; found " + repr(candidates))
    return candidates[0]


def calculate_pose_metrics(predicted, residue_rows, contact_map, deposited):
    _require(set(chain.id for chain in predicted) == {"A", "B"}, "Expected predicted chains A and B")
    predicted_a = _standard(predicted["A"])
    predicted_b = _standard(predicted["B"])
    _require(len(predicted_a) == 374, "Predicted Gc residue count differs from 374")
    rows_a = {int(row["predicted_position"]): row for row in residue_rows if row["predicted_chain"] == "A"}
    rows_b = {int(row["predicted_position"]): row for row in residue_rows if row["predicted_chain"] == "B"}
    _require(set(rows_a) == set(range(1, 375)) and set(rows_b) == set(range(1, 243)), "Control residue map is incomplete")
    gc_by_position = {int(row["author_seq_id"]): index - 1 for index, row in rows_a.items()}
    variable_indices = [index - 1 for index, row in rows_b.items() if row["construct_role"].endswith("variable_domain")]
    _require(len(variable_indices) == 220, "Predicted A5 variable-domain map is incomplete")
    distances = _distance_matrix(predicted_a, predicted_b, ca_only=False)
    hotspots = []
    for position in (85, 86, 94, 95, 97, 100):
        nearest = float(distances[gc_by_position[position], variable_indices].min())
        hotspots.append({"gc_position": position, "nearest_variable_domain_distance_angstrom": nearest, "within_5_angstrom": nearest <= 5.0})
    recovered = []
    for pair in contact_map["pairs"]:
        a_index = gc_by_position[int(pair["gc_position"])]
        b_index = int(pair["predicted_b_position"]) - 1
        predicted_distance = float(distances[a_index, b_index])
        recovered.append({
            "gc_position": pair["gc_position"],
            "a5_chain": pair["a5_chain"],
            "a5_residue": pair["a5_residue"],
            "a5_insertion_code": pair["a5_insertion_code"],
            "predicted_b_position": pair["predicted_b_position"],
            "deposited_distance_angstrom": pair["deposited_distance_angstrom"],
            "predicted_distance_angstrom": predicted_distance,
            "contact_cutoff_angstrom": pair["contact_cutoff_angstrom"],
            "recovered_within_deposited_cutoff": predicted_distance <= pair["contact_cutoff_angstrom"],
        })

    deposited_a = {(residue.id[1], residue.id[2].strip()): residue for residue in _standard(deposited["A"])}
    target_pairs = []
    for row in rows_a.values():
        key = (int(row["author_seq_id"]), row["insertion_code"].strip())
        _require(key in deposited_a, "Predicted Gc residue is absent from deposited target: " + repr(key))
        target_pairs.append((deposited_a[key]["CA"], predicted_a[int(row["predicted_position"]) - 1]["CA"]))
    fit = Superimposer()
    fit.set_atoms([pair[0] for pair in target_pairs], [pair[1] for pair in target_pairs])
    target_global_rmsd = float(fit.rms)
    fit.apply(list(predicted.get_atoms()))
    footprint_positions = sorted({int(pair["gc_position"]) for pair in contact_map["pairs"]})
    local_pairs = []
    for position in footprint_positions:
        row = rows_a[gc_by_position[position] + 1]
        key = (int(row["author_seq_id"]), row["insertion_code"].strip())
        local_pairs.append((deposited_a[key]["CA"], predicted_a[gc_by_position[position]]["CA"]))

    a5_by_key = {}
    for row in rows_b.values():
        if row["deposited_chain"]:
            key = (row["deposited_chain"], int(row["deposited_residue_id"]), row["deposited_insertion_code"].strip())
            a5_by_key[key] = predicted_b[int(row["predicted_position"]) - 1]
    a5_pairs = []
    for chain_name in ("H", "L"):
        for residue in _standard(deposited[chain_name]):
            key = (chain_name, residue.id[1], residue.id[2].strip())
            _require(key in a5_by_key, "Deposited A5 residue is absent from prediction: " + repr(key))
            a5_pairs.append((residue["CA"], a5_by_key[key]["CA"]))
    interface_keys = {
        (pair["a5_chain"], int(pair["a5_residue"]), pair["a5_insertion_code"].strip())
        for pair in contact_map["pairs"] if pair["a5_variable_domain"]
    }
    deposited_a5 = {
        (chain_name, residue.id[1], residue.id[2].strip()): residue
        for chain_name in ("H", "L") for residue in _standard(deposited[chain_name])
    }
    interface_pairs = [(deposited_a5[key]["CA"], a5_by_key[key]["CA"]) for key in sorted(interface_keys)]
    domain_rmsd = {}
    for chain_name in ("H", "L"):
        pairs = [(residue["CA"], a5_by_key[(chain_name, residue.id[1], residue.id[2].strip())]["CA"]) for residue in _standard(deposited[chain_name])]
        domain_rmsd[chain_name] = _separate_fit_rmsd(pairs)
    return {
        "hotspots": hotspots,
        "hotspots_with_variable_domain_contact_within_5_angstrom": sum(item["within_5_angstrom"] for item in hotspots),
        "deposited_pairs": recovered,
        "deposited_pairs_recovered_within_deposited_cutoff": sum(item["recovered_within_deposited_cutoff"] for item in recovered),
        "recovery_by_cutoff": {
            str(cutoff): {
                "pair_count": sum(item["contact_cutoff_angstrom"] == cutoff for item in recovered),
                "recovered_count": sum(item["contact_cutoff_angstrom"] == cutoff and item["recovered_within_deposited_cutoff"] for item in recovered),
            } for cutoff in (4.0, 4.5, 5.0)
        },
        "binder_target_heavy_atom_pairs_below_2_angstrom": int((distances < 2.0).sum()),
        "target_global_ca_rmsd_angstrom": target_global_rmsd,
        "a5_footprint_target_ca_rmsd_after_global_fit_angstrom": _direct_rmsd(local_pairs),
        "a5_variable_domain_ca_rmsd_after_target_fit_angstrom": _direct_rmsd(a5_pairs),
        "a5_interface_ca_rmsd_after_target_fit_angstrom": _direct_rmsd(interface_pairs),
        "a5_separate_domain_ca_rmsd_angstrom": domain_rmsd,
    }


def run_control_review(root, live_record_path, output_dir, policy_path=DEFAULT_POLICY, residue_map_path=DEFAULT_RESIDUE_MAP, contacts_path=DEFAULT_CONTACTS, snapshot_path=DEFAULT_SNAPSHOT):
    root = Path(root)
    output_dir = Path(output_dir)
    source = SourceDocuments(root)
    live = source.load(live_record_path)
    policy = source.load(policy_path)
    contacts = source.load(contacts_path)
    source.register_file(residue_map_path)
    source.register_file(snapshot_path, EXPECTED_SNAPSHOT_SHA256)
    _require(policy["status"] == "frozen", "Control review policy is not frozen")
    _require(live["live_submitted"] is True and live["terminal_job"]["JobStatus"] == "Complete", "Control job is not complete")
    _require(live["cap_status"] == "within_cap", "Control exceeded its provider cap")
    inventory_record = live["output_inventory"]
    archive_path = Path(inventory_record["archive_path"])
    source.register_file(archive_path, inventory_record["archive_sha256"])
    inspection = inspect_archive(root / archive_path, inventory_record["archive_sha256"], inventory_record["files"])
    residue_rows = _load_residue_map(root / residue_map_path)
    deposited_models = list(MMCIFParser(QUIET=True).get_structure("5LJY", root / snapshot_path))
    _require(len(deposited_models) == 1, "Expected one deposited model")
    with ZipFile(root / archive_path) as archive:
        member = _predicted_member(archive, inspection)
        predicted = _structure(archive.read(member), Path(member).suffix.lower())
        confidence = None
        if "metrics.csv" in archive.namelist():
            confidence_row = next(csv.DictReader(io.StringIO(archive.read("metrics.csv").decode("utf-8"))))
            confidence = {
                key: float(value) if key in {"confidence_score", "ptm", "iptm", "complex_plddt", "ipSAE_AB", "ipSAE_BA", "ipSAE_interface"} else value
                for key, value in confidence_row.items() if key in {"confidence_score", "ptm", "iptm", "complex_plddt", "ipSAE_AB", "ipSAE_BA", "ipSAE_interface"}
            }
        template_evidence = archive.read("predictions/result/result.yaml").decode("utf-8") if "predictions/result/result.yaml" in archive.namelist() else ""
    normalized_sequence = live["normalized_settings_redacted"]["sequence"].split(":")
    _require(len(normalized_sequence) == 2, "Normalized control sequence is malformed")
    _require(len(_standard(predicted["A"])) == len(normalized_sequence[0]) == 374, "Predicted/normalized Gc length mismatch")
    _require(len(_standard(predicted["B"])) == len(normalized_sequence[1]) == 242, "Predicted/normalized A5 length mismatch")
    _require("templates:" in template_evidence and "chain_id: ['A']" in template_evidence, "Custom Gc template use was not confirmed in result.yaml")
    metrics = calculate_pose_metrics(predicted, residue_rows, contacts, deposited_models[0])
    review_rule = policy["pose_review"]
    passed = (
        metrics["hotspots_with_variable_domain_contact_within_5_angstrom"] >= review_rule["minimum_hotspots_with_variable_domain_contact_within_5_angstrom"]
        and metrics["deposited_pairs_recovered_within_deposited_cutoff"] >= review_rule["minimum_deposited_variable_domain_pairs_recovered_within_deposited_cutoff"]
    )
    review = {
        "schema_version": 1,
        "created_utc": utc_now(),
        "status": "contact_rule_passed_full_pose_uncertified" if passed else "contact_rule_not_passed",
        "evidence_status": "computed_provisional",
        "job_name": live["job_name"],
        "request_digest": live["request_digest"],
        "archive": {"path": archive_path.as_posix(), "sha256": inventory_record["archive_sha256"], "predicted_member": member, "member_digests_verified": True},
        "control_passed": passed,
        "full_pose_certified": False,
        "custom_gc_template_used": True,
        "confidence_diagnostics": confidence,
        "confidence_interpretation": "Model confidence and ipSAE are secondary diagnostics, not affinity or proof of binding and not a substitute for target-aligned pose agreement.",
        "metrics": metrics,
        "pass_rule": {
            "minimum_hotspots": review_rule["minimum_hotspots_with_variable_domain_contact_within_5_angstrom"],
            "actual_hotspots": metrics["hotspots_with_variable_domain_contact_within_5_angstrom"],
            "minimum_deposited_pairs": review_rule["minimum_deposited_variable_domain_pairs_recovered_within_deposited_cutoff"],
            "actual_deposited_pairs": metrics["deposited_pairs_recovered_within_deposited_cutoff"],
        },
        "interpretation": "The contact-based rule passed, but full atomic pose recovery is not certified. Large target-aligned and interface RMSD values must be reviewed alongside the recovered contacts. This one-seed/one-sample computational canary is not measured binding, affinity, specificity, expression, or viral neutralisation.",
        "next_action": "Do not generate yet: review target/interface drift and template-conditioned conformational divergence. A design preflight requires a separate successor review." if passed else "Do not expand generation or repeat the same control automatically. Diagnose the fixed-target prediction before selecting another approach.",
        "caveat_ledger": {
            "actually_done": "Verified the completed job and every archive member, matched the normalized chain lengths and explicit residue map, and recomputed A5 variable-domain hotspot contacts, deposited pair recovery, clashes, target-aligned local geometry, and separate A5 domain fits.",
            "evidence_type": "Offline analysis of a real Boltz prediction; all scientific interpretations remain computational and provisional.",
            "source_input_digest": live["input_sha256"],
            "source_output_digest": inventory_record["archive_sha256"],
            "unknowns": ["Whether the result reproduces across seeds or predictors remains unknown.", "Experimental binding, expression, specificity, and neutralisation remain unobserved."],
            "missing_checks": ["No additional seed, predictor, or experimental validation was run."],
            "interpretation_limitations": policy["caveat_ledger"],
        },
        "source_digests": dict(sorted(source.digests.items())),
        "source_unchanged": True,
        "new_provider_jobs_requested": False,
        "generation_authorized": False,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    review_path = output_dir / "fixed_target_control_review.json"
    write_json(review_path, review)
    handoff = {
        "schema_version": 1,
        "created_utc": review["created_utc"],
        "status": review["status"],
        "control_passed": passed,
        "full_pose_certified": False,
        "active_jobs": [],
        "new_provider_jobs_requested": False,
        "generation_authorized": False,
        "review": {"path": review_path.as_posix(), "sha256": sha256_file(review_path)},
        "next_action": review["next_action"],
        "source_unchanged": True,
    }
    write_json(output_dir / "handoff.json", handoff)
    source.assert_unchanged()
    return review


def main(argv=None):
    parser = argparse.ArgumentParser(prog="stage3.fixed_target_control_review", description="Evaluate a completed fixed-target Boltz A5 control offline")
    parser.add_argument("--root", default=".")
    parser.add_argument("--live-record", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--policy", default=DEFAULT_POLICY)
    parser.add_argument("--residue-map", default=DEFAULT_RESIDUE_MAP)
    parser.add_argument("--contacts", default=DEFAULT_CONTACTS)
    parser.add_argument("--snapshot", default=DEFAULT_SNAPSHOT)
    args = parser.parse_args(argv)
    try:
        review = run_control_review(args.root, args.live_record, args.output_dir, args.policy, args.residue_map, args.contacts, args.snapshot)
    except (RealIntegrationError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage3.fixed_target_control_review: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps({"status": review["status"], "control_passed": review["control_passed"], "pass_rule": review["pass_rule"]}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
