import argparse
import csv
import json
import os
import sys
from pathlib import Path

from Bio.Data.IUPACData import protein_letters_3to1_extended
from Bio.PDB import PDBParser

from stage1.provider.client import ProviderError, ProviderHTTPError, TamarindClient
from stage1.provider.live_baseline import ledger_snapshots, scrub_account
from stage1.provider.redact import redact
from stage1.util import canonical_digest, sha256_bytes, sha256_file, utc_now, write_json
from stage2.source_documents import RealIntegrationError, SourceDocuments, _require


A5_POSITIONS = (85, 86, 94, 95, 97, 100)
A5_SITE_ID = "A5_contacts_4.5_connected_exposed_6"
TARGET_FILE = "target_5LJY_gc.pdb"


def _relative(root, path):
    path = Path(path)
    return path.relative_to(root) if path.is_absolute() else path


def _rounded(value):
    return round(float(value), 6)


def _residue_map(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return {
            (row["pdb_id"], row["auth_asym_id"], int(row["auth_seq_id"]), row["insertion_code"].strip()): row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["coordinate_status"] == "observed"
        }


def _connected(positions, edges):
    parent = {position: position for position in positions}

    def find(position):
        while parent[position] != position:
            parent[position] = parent[parent[position]]
            position = parent[position]
        return position

    for edge in edges:
        left, right = edge["gc_positions"]
        if left in parent and right in parent:
            parent[find(left)] = find(right)
    return len({find(position) for position in positions}) == 1


def build_target_sites(root, target_config_path, contacts_path, policy_path, output_path):
    root = Path(root)
    target_config_path = _relative(root, target_config_path)
    contacts_path = _relative(root, contacts_path)
    policy_path = _relative(root, policy_path)
    source = SourceDocuments(root)
    target_config = source.load(target_config_path)
    contacts = source.load(contacts_path)
    policy = source.load(policy_path)
    _require(policy["status"] == "frozen", "Stage 3 policy is not frozen")
    _require(policy["scope"]["target_sha256"] == target_config["target_sha256"], "Stage 3 policy/target digest mismatch")
    residue_map_path = Path(target_config["input_provenance"]["residue_map_path"])
    source.register_file(residue_map_path, target_config["input_provenance"]["residue_map_sha256"])
    _require(contacts["input_provenance"]["residue_map_sha256"] == target_config["input_provenance"]["residue_map_sha256"], "Contact/residue-map digest mismatch")
    metrics_path = Path(target_config["metrics_provenance"]["path"])
    metrics = source.load(metrics_path)
    _require(source.digests[metrics_path.as_posix()] == target_config["metrics_sha256"], "Patch-metrics digest mismatch")
    target_path = Path(target_config_path).parent / target_config["target_file"]
    source.register_file(target_path, target_config["target_sha256"])
    review_path = Path(target_config["decision_provenance"]["path"])
    source.load(review_path)
    residue_rows = _residue_map(root / residue_map_path)
    target_structure = PDBParser(QUIET=True).get_structure("target", root / target_path)[0]
    target_residues = {residue.id[1]: residue for residue in target_structure["A"].get_residues() if residue.id[0] == " "}
    _require(target_config["hotspot_validation"]["status"] == "provisional_verified", "3D8 hotspot verification is not provisional_verified")
    sites = {}
    for site_id, hotspot_documents in (("3D8", target_config["hotspots"]),):
        positions = [int(item["gc_position"]) for item in hotspot_documents]
        _require(positions == policy["scope"]["sites"][site_id]["hotspots"], "3D8 hotspot set differs from Stage 3 policy")
        identities = []
        for item in hotspot_documents:
            position = int(item["gc_position"])
            row = residue_rows[("5LJY", "A", position, "")]
            residue = target_residues[position]
            _require(protein_letters_3to1_extended[residue.resname.capitalize()] == row["expected_residue"], "3D8 target residue identity mismatch")
            identities.append({
                "gc_position": position,
                "uniprot_position": int(row["uniprot_position"]),
                "chain": "A",
                "author_seq_id": str(position),
                "insertion_code": "",
                "residue_name": residue.resname,
                "observed_coordinates": True,
                "backbone_ordered": item["backbone_ordered"],
                "fully_modeled": item["fully_modeled"],
                "exposure_evidence": item["exposure_evidence"],
                "glycan_occlusion_evidence": item["occlusion_evidence"],
            })
        sites[site_id] = {
            "site_id": site_id,
            "evidence_status": "computed_provisional",
            "evidence_type": "Peptide mapping and alanine scanning, not an observed atomic antibody contact map",
            "hotspots": positions,
            "binding_site": {"A": " ".join(str(position) for position in positions)},
            "residue_identities": identities,
            "caveats": [
                "The three residues are a provisional connected design choice, not site certification.",
                "Exposure values are close to the heuristic threshold and assay conformation is unknown.",
            ],
        }
    patch = next(item for item in metrics["patches"] if item["pdb_id"] == "5LJY" and item["patch_id"] == "A5_contacts_4.5")
    residues = {int(item["gc_position"]): item for item in patch["residue_metrics"]}
    _require(set(A5_POSITIONS) <= set(residues), "Selected A5 hotspot is absent from the observed 4.5-angstrom contact patch")
    identities = []
    for position in A5_POSITIONS:
        item = residues[position]
        row = residue_rows[("5LJY", "A", position, "")]
        residue = target_residues[position]
        variant = item["policy_evidence"]["cleaned_target"]["model_altloc_variants"][0]
        car = {key: value["car"] for key, value in variant["car"].items()}
        glycan_distance = item["nearest_deposited_glycan"]["distance_angstrom"]
        _require(item["coordinate_status"] == "observed" and item["ordered_in_selected_model"] is True, "A5 hotspot lacks observed ordered coordinates")
        _require(variant["backbone_ordered"] is True and variant["fully_modeled"] is True and not variant["missing_heavy_atoms"], "A5 hotspot is not fully modeled")
        _require(all(value >= 0.2 for value in car.values()), "A5 hotspot fails the existing CAR exposure rule")
        _require(glycan_distance > 4.5, "A5 hotspot has deposited glycan occlusion")
        _require(protein_letters_3to1_extended[residue.resname.capitalize()] == row["expected_residue"] == item["expected_residue"], "A5 target residue identity mismatch")
        identities.append({
            "gc_position": position,
            "uniprot_position": int(row["uniprot_position"]),
            "chain": "A",
            "author_seq_id": str(position),
            "insertion_code": "",
            "residue_name": residue.resname,
            "observed_coordinates": True,
            "backbone_ordered": True,
            "fully_modeled": True,
            "car_100_400_960": [car["100"], car["400"], car["960"]],
            "car_threshold_inclusive": 0.2,
            "a5_masking_sasa_delta_A2": item["a5_masking_sasa_delta_A2"],
            "nearest_deposited_glycan_distance_angstrom": glycan_distance,
            "deposited_glycan_sasa_delta_A2": item["deposited_glycan_sasa_delta_A2"],
        })
    graph = patch["surface_coherence"]["graphs"]["4.5"]
    _require(_connected(A5_POSITIONS, graph["edges"]), "Selected A5 hotspots are not connected at 4.5 angstrom")
    connecting_edges = [edge for edge in graph["edges"] if set(edge["gc_positions"]) <= set(A5_POSITIONS)]
    sites[A5_SITE_ID] = {
        "site_id": A5_SITE_ID,
        "evidence_status": "computed_provisional_from_observed_complex",
        "evidence_type": "Experimentally observed 5LJY A5 contact map with computed exposure, coordinate, glycan, and connectivity metrics",
        "source_patch_id": "A5_contacts_4.5",
        "hotspots": list(A5_POSITIONS),
        "binding_site": {"A": " ".join(str(position) for position in A5_POSITIONS)},
        "residue_identities": identities,
        "selection_rule": "Connected six-residue path 85-86-94-95-97-100 within the observed 4.5-angstrom A5 contact map; every residue passes CAR >= 0.2 at all three radii, is fully modeled and backbone ordered, and has no deposited glycan within 4.5 angstrom.",
        "connecting_edges": connecting_edges,
        "caveats": [
            "5LJY is A5-stabilised; antibody-associated ordering and the purified assay conformation remain unknown.",
            "Observed A5 contacts do not prove A5/3G1 equivalence or that a new binder can use the same site.",
            "Exposure, contact distance, and deposited glycan non-occlusion are not binding or assay-compatibility evidence.",
        ],
    }
    result = {
        "schema_version": 1,
        "created_utc": utc_now(),
        "evidence_status": "computed_provisional",
        "status": "provisional_two_site_pilot_targets_verified",
        "target": {
            "path": target_path.as_posix(),
            "sha256": target_config["target_sha256"],
            "chain": "A",
            "registered_name": TARGET_FILE,
        },
        "sites": sites,
        "policy": {"path": Path(policy_path).as_posix(), "sha256": sha256_file(root / policy_path)},
        "source_digests": dict(sorted(source.digests.items())),
        "caveat_ledger": [
            "Both scientific site outcomes remain provisional and uncertified.",
            "Unknown assay conformation, glycan occupancy and reach, domain boundaries, and target His-tag placement remain caveats.",
            "The A5 control's failed no-MSA prediction is not evidence against the deposited A5 interface itself.",
            "No new candidate, prediction, or provider job is created by this target selection.",
        ],
        "source_unchanged": True,
    }
    source.assert_unchanged()
    write_json(output_path, result)
    source.assert_unchanged()
    return result


def draft_requests(target_sites, msa_draft):
    cases = []
    for modality, binder_type in (("protein", "protein"), ("nanobody", "de-novo-nanobody")):
        for short_site, site_id in (("3d8", "3D8"), ("a5", A5_SITE_ID)):
            site = target_sites["sites"][site_id]
            settings = {
                "binderType": binder_type,
                "targetFile": TARGET_FILE,
                "targetChains": "A",
                "bindingSite": site["binding_site"],
                "scaffold": "default",
                "numDesigns": 5,
                "budget": 2,
                "omitAAs": "C",
                "filterBindingSite": True,
                "runIpsae": True,
                "saveIntermediates": True,
                "skipRefolding": False,
            }
            if binder_type == "protein":
                settings["lengthRange"] = "90,120"
            cases.append({
                "case_id": f"boltzgen_{modality}_{short_site}",
                "type": "boltzgen",
                "job_name": f"stage3-gc-bg-{modality}-{short_site}-fa020360",
                "site_id": site_id,
                "modality": modality,
                "settings": settings,
                "input_sha256": target_sites["target"]["sha256"],
                "cap": {"units": "provider_jobs", "value": 1, "scope": "One bounded BoltzGen pilot with five raw designs and two final designs"},
            })
    control_settings = dict(msa_draft["settings"])
    _require(control_settings["useMSA"] is True, "A5 control is not MSA-enabled")
    cases.append({
        "case_id": "chai_a5_msa_control",
        "type": "chai",
        "job_name": "stage3-gc-chai-a5-msa-control-fa020360",
        "site_id": "A5_positive_control",
        "modality": "positive_control",
        "settings": control_settings,
        "input_sha256": sha256_bytes(control_settings["sequence"].encode("ascii")),
        "cap": {"units": "provider_jobs", "value": 1, "scope": "One MSA-enabled A5 control; one seed and one sample"},
    })
    return cases


def _target_registered(files, target_file=TARGET_FILE):
    for item in files:
        if isinstance(item, str) and (item == target_file or item.endswith("/" + target_file)):
            return True
    return False


def _absent_job(client, job_name):
    try:
        row = client.get_job(job_name)
    except ProviderHTTPError as error:
        if error.status == 400 and "not found" in str(error.detail).lower():
            return True, None
        raise
    return False, row


def validate_pilot(root, target_sites_path, policy_path, msa_draft_path, output_dir):
    root = Path(root)
    target_sites_path = _relative(root, target_sites_path)
    policy_path = _relative(root, policy_path)
    msa_draft_path = _relative(root, msa_draft_path)
    output_dir = Path(output_dir)
    source = SourceDocuments(root)
    target_sites = source.load(target_sites_path)
    policy = source.load(policy_path)
    msa_draft = source.load(msa_draft_path)
    _require(target_sites["policy"]["sha256"] == sha256_file(root / policy_path), "Target selection used a different policy")
    cases = draft_requests(target_sites, msa_draft)
    _require(len(cases) == policy["scope"]["provider_job_cap"] == 5, "Pilot request count differs from policy cap")
    client = TamarindClient("https://app.tamarind.bio/api", api_key=os.environ.get("TAMARIND_API_KEY"))
    starting_ledger = ledger_snapshots(client)
    files = client.request("GET", "/files").json()
    target_registered = _target_registered(files)
    requests_dir = output_dir / "requests"
    validations_dir = output_dir / "validations"
    requests_dir.mkdir(parents=True, exist_ok=True)
    validations_dir.mkdir(parents=True, exist_ok=True)
    validated = []
    for case in cases:
        absent, existing = _absent_job(client, case["job_name"])
        verdict = None
        normalized = None
        digest = None
        if absent:
            verdict = client.request(
                "POST",
                "/validate-job",
                payload={"type": case["type"], "settings": case["settings"], "jobName": case["job_name"]},
            ).json()
            if verdict.get("valid") and not verdict.get("unrecognized_settings"):
                normalized = verdict["normalized"]
                digest = canonical_digest({"type": case["type"], "settings": normalized})
        record = dict(case)
        record.update({
            "schema_version": 1,
            "created_utc": utc_now(),
            "job_name_absent_before_validation": absent,
            "existing_job": scrub_account(existing),
            "validation": scrub_account(redact(verdict)),
            "normalized_settings_redacted": scrub_account(normalized),
            "normalized_request_digest": digest,
            "requested_provider_jobs": verdict.get("quota", {}).get("requested", 1) if verdict else 0,
            "approved": False,
            "approval_status": "pending_user_approval" if digest else "not_ready",
            "live_submitted": False,
            "submission_attempts": 0,
            "provider_compute_jobs_created": 0,
        })
        request_path = requests_dir / (case["case_id"] + ".json")
        validation_path = validations_dir / (case["case_id"] + ".json")
        write_json(request_path, record)
        write_json(validation_path, {
            "case_id": case["case_id"],
            "job_name": case["job_name"],
            "job_name_absent_before_validation": absent,
            "validation": record["validation"],
            "normalized_settings_redacted": record["normalized_settings_redacted"],
            "normalized_request_digest": digest,
            "live_submitted": False,
            "submission_attempts": 0,
        })
        record["request_path"] = str(request_path)
        record["request_sha256"] = sha256_file(request_path)
        record["validation_path"] = str(validation_path)
        record["validation_sha256"] = sha256_file(validation_path)
        validated.append(record)
    ending_ledger = ledger_snapshots(client)
    total_requested = sum(case["requested_provider_jobs"] for case in validated)
    all_valid = all(case["normalized_request_digest"] for case in validated)
    approval_ready = bool(all_valid and target_registered and total_requested <= 5)
    package = {
        "schema_version": 1,
        "package_id": "STAGE3-BOLTZGEN-PILOT-001",
        "created_utc": utc_now(),
        "status": "validated_pending_explicit_user_approval" if approval_ready else "not_ready_for_approval",
        "approval_ready": approval_ready,
        "approved": False,
        "live_submitted": False,
        "submission_attempts": 0,
        "provider_compute_jobs_created": 0,
        "target_file_registered": target_registered,
        "target_sites": {"path": Path(target_sites_path).as_posix(), "sha256": sha256_file(root / target_sites_path)},
        "policy": {"path": Path(policy_path).as_posix(), "sha256": sha256_file(root / policy_path)},
        "msa_draft": {"path": Path(msa_draft_path).as_posix(), "sha256": sha256_file(root / msa_draft_path)},
        "cases": validated,
        "total_cap": {
            "units": "provider_jobs",
            "value": 5,
            "requested_provider_jobs": total_requested,
            "raw_designs": 20,
            "final_boltzgen_designs": 8,
            "scope": "Four bounded BoltzGen pilots and one MSA-enabled A5 control; no variants, retries, expansion, candidate prediction, or submission CSV",
        },
        "package_normalized_digest": canonical_digest([
            {"case_id": case["case_id"], "type": case["type"], "job_name": case["job_name"], "normalized_request_digest": case["normalized_request_digest"]}
            for case in validated
        ]),
        "starting_ledger": starting_ledger,
        "ending_ledger": ending_ledger,
        "settled_billing": "unknown",
        "caveats": [
            "Validation and file/job lookup created no compute jobs and did not submit requests.",
            "Both epitope hypotheses and all predicted designs remain provisional until candidate-specific evidence passes the frozen policy.",
            "One A5 seed and sample are calibration evidence only, not independent validation or automatic rejection of candidates.",
            "Provider runtime, outputs, final billing, design quality, binding, expression, specificity, and neutralisation remain unknown.",
        ],
        "source_digests": dict(sorted(source.digests.items())),
        "source_unchanged": True,
    }
    package_path = output_dir / "pilot_package.json"
    write_json(package_path, package)
    handoff = {
        "schema_version": 1,
        "created_utc": package["created_utc"],
        "status": package["status"],
        "approval_ready": approval_ready,
        "live_submitted": False,
        "provider_compute_jobs_created": 0,
        "package": {"path": str(package_path), "sha256": sha256_file(package_path), "package_normalized_digest": package["package_normalized_digest"]},
        "total_cap": package["total_cap"],
        "current_action": "Review the exact normalized requests and total cap. Submit nothing until the user explicitly approves this package; otherwise revise and revalidate.",
        "resume": {
            "entrypoints": [str(output_dir / "handoff.json"), str(package_path), str(target_sites_path), str(policy_path)],
            "provider_submission": "Not authorized by validation or by this handoff.",
            "next_offline_step": "After any approved jobs complete, download and verify outputs, then apply the frozen Stage 3 shortlist gates before any independent candidate prediction.",
        },
        "source_unchanged": True,
    }
    handoff_path = output_dir / "handoff.json"
    write_json(handoff_path, handoff)
    source.assert_unchanged()
    return handoff


def parser():
    result = argparse.ArgumentParser(prog="stage3.pilot", description="Prepare and validate the bounded Stage 3 pilot without submitting jobs")
    subparsers = result.add_subparsers(dest="command", required=True)
    targets = subparsers.add_parser("targets")
    targets.add_argument("--root", default=".")
    targets.add_argument("--target-config", required=True)
    targets.add_argument("--contacts", required=True)
    targets.add_argument("--policy", required=True)
    targets.add_argument("--output", required=True)
    validate = subparsers.add_parser("validate")
    validate.add_argument("--root", default=".")
    validate.add_argument("--target-sites", required=True)
    validate.add_argument("--policy", required=True)
    validate.add_argument("--msa-draft", required=True)
    validate.add_argument("--output-dir", required=True)
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if args.command == "targets":
            result = build_target_sites(args.root, args.target_config, args.contacts, args.policy, args.output)
        else:
            result = validate_pilot(args.root, args.target_sites, args.policy, args.msa_draft, args.output_dir)
    except (RealIntegrationError, ProviderError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage3.pilot: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
