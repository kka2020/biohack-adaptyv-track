import argparse
import csv
import io
import json
import os
import sys
from pathlib import Path

from Bio.Data.IUPACData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser, PDBParser

from stage1.provider.client import ProviderError, TamarindClient
from stage1.provider.live_baseline import ledger_snapshots, scrub_account
from stage1.provider.redact import redact
from stage1.util import atomic_write, canonical_digest, read_json, sha256_bytes, sha256_file, utc_now, write_json
from stage2.source_documents import RealIntegrationError, SourceDocuments, _require
from stage3.pilot import _absent_job


DEFAULT_POLICY = "config/stage3_fixed_target_control_policy.json"
DEFAULT_RESET = "artifacts/stage3/offline-reset/target_reset.json"
DEFAULT_PLAN = "artifacts/stage3/offline-reset/fixed_target_control_plan.json"
DEFAULT_A5 = "artifacts/stage3/a5-reference-reset/a5_construct_candidates.json"
DEFAULT_CONTACTS = "artifacts/stage3/a5-reference-reset/contact_map.json"
DEFAULT_POSE = "artifacts/stage2/a5-pose-review/pose_review.json"
ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")
RESIDUE_MAP_FIELDS = [
    "predicted_chain", "predicted_position", "construct_role", "residue_name",
    "author_chain_id", "author_seq_id", "insertion_code",
    "deposited_chain", "deposited_residue_id", "deposited_insertion_code",
]


def _sequence(residues):
    return "".join(protein_letters_3to1_extended[residue.resname.capitalize()] for residue in residues)


def _standard(chain):
    return [residue for residue in chain.get_residues() if residue.id[0] == " "]


def _row(predicted_chain, position, role, residue, author_chain="", author_id="", insertion="", deposited_chain="", deposited_id="", deposited_insertion=""):
    return {
        "predicted_chain": predicted_chain,
        "predicted_position": position,
        "construct_role": role,
        "residue_name": residue,
        "author_chain_id": author_chain,
        "author_seq_id": author_id,
        "insertion_code": insertion,
        "deposited_chain": deposited_chain,
        "deposited_residue_id": deposited_id,
        "deposited_insertion_code": deposited_insertion,
    }


def _residue_map(gc_residues, a5_sequence, a5_segments, deposited):
    rows = []
    for index, residue in enumerate(gc_residues, 1):
        rows.append(_row("A", index, "Gc_observed", residue.resname, "A", residue.id[1], residue.id[2].strip(), "A", residue.id[1], residue.id[2].strip()))
    assigned = {}
    for segment in a5_segments:
        for position in range(segment["start"], segment["end"] + 1):
            assigned[position] = segment["role"]
    _require(set(assigned) == set(range(1, len(a5_sequence) + 1)), "A5 sequence segments do not cover the trimmed construct")
    variable_rows = {}
    for chain_name in ("H", "L"):
        deposited_residues = _standard(deposited[chain_name])
        deposited_sequence = _sequence(deposited_residues)
        start = a5_sequence.find(deposited_sequence)
        _require(start >= 0 and a5_sequence.find(deposited_sequence, start + 1) < 0, "Deposited A5 sequence map is not unique: " + chain_name)
        for offset, residue in enumerate(deposited_residues):
            position = start + offset + 1
            _require(assigned[position] == chain_name + "_variable_domain", "A5 segment/domain mismatch: " + chain_name)
            variable_rows[position] = residue
    for index, residue_name in enumerate(a5_sequence, 1):
        deposited_residue = variable_rows.get(index)
        rows.append(_row(
            "B", index, assigned[index], residue_name,
            deposited_chain=deposited_residue.get_parent().id if deposited_residue is not None else "",
            deposited_id=deposited_residue.id[1] if deposited_residue is not None else "",
            deposited_insertion=deposited_residue.id[2].strip() if deposited_residue is not None else "",
        ))
    _require(len(variable_rows) == 220, "A5 variable-domain residue count mismatch")
    return rows


def _residue_map_tsv(rows):
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=RESIDUE_MAP_FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def _assert_case(case, policy):
    control = policy["control"]
    settings = case["settings"]
    gc_sequence, a5_sequence = settings["sequence"].split(":")
    _require(len(gc_sequence) == policy["target"]["observed_residue_count"] == 374, "Control does not use the observed 374-residue Gc construct")
    _require(len(a5_sequence) == control["a5_residue_count"] == 242, "Control does not use the 242-residue A5 construct")
    _require(set(gc_sequence + a5_sequence) <= ALPHABET, "Control contains nonstandard residues")
    _require(sha256_bytes(a5_sequence.encode("ascii")) == control["a5_sequence_sha256"], "A5 sequence digest mismatch")
    _require("WSHPQFEK" not in a5_sequence, "Purification-tag sequence remains in A5")
    _require(case["job_name"] == control["job_name"], "Control job name differs from frozen policy")
    for key, expected in (
        ("version", control["version"]), ("inputFormat", control["input_format"]),
        ("useMSA", control["use_msa"]), ("numSeeds", control["num_seeds"]),
        ("numSamples", control["num_samples"]), ("seed", control["seed"]),
        ("runIpsae", control["run_ipsae"]), ("ipsaeInterface", control["ipsae_interface"]),
        ("targetChains", control["target_chains"]),
    ):
        _require(settings.get(key) == expected, "Control setting differs from frozen policy: " + key)
    _require(settings.get("templateFiles") == [policy["target"]["registered_name"]], "Control must use exactly the reset Gc template")
    _require(settings.get("templateMapping") == [control["template_mapping"]], "Control template mapping differs from frozen policy")
    _require("numDesigns" not in settings and "binderType" not in settings, "Control contains design settings")


def _assert_normalized(case, normalized):
    _assert_case(case, {"control": {
        "job_name": case["job_name"],
        "a5_residue_count": 242,
        "a5_sequence_sha256": sha256_bytes(case["settings"]["sequence"].split(":")[1].encode("ascii")),
        "version": "2.2.1", "input_format": "sequence", "use_msa": True,
        "num_seeds": 1, "num_samples": 1, "seed": 1, "run_ipsae": True,
        "ipsae_interface": True, "target_chains": "A",
        "template_mapping": case["settings"]["templateMapping"][0],
    }, "target": {"observed_residue_count": 374, "registered_name": case["settings"]["templateFiles"][0]}})
    settings = case["settings"]
    for key in ("sequence", "version", "inputFormat", "useMSA", "numSeeds", "numSamples", "seed", "runIpsae", "ipsaeInterface", "targetChains", "templateMapping"):
        _require(normalized.get(key) == settings[key], "Normalized control changed field: " + key)
    template_files = normalized.get("templateFiles")
    _require(isinstance(template_files, list) and len(template_files) == 1, "Normalized control must retain one template file")
    _require(template_files[0].split("/")[-1] == settings["templateFiles"][0], "Normalized control changed template identity")


def prepare_control(root, policy_path=DEFAULT_POLICY):
    root = Path(root)
    source = SourceDocuments(root)
    policy = source.load(policy_path)
    reset = source.load(DEFAULT_RESET)
    plan = source.load(DEFAULT_PLAN)
    a5_document = source.load(DEFAULT_A5)
    source.load(DEFAULT_CONTACTS)
    pose = source.load(DEFAULT_POSE)
    _require(policy["status"] == "frozen", "Fixed-target control policy is not frozen")
    _require(policy["scope"]["control_only"] is True and policy["scope"]["provider_job_cap"] == 1, "Policy is not a one-job control")
    _require(reset["target"]["sha256"] == policy["target"]["sha256"], "Reset/policy target digest mismatch")
    target_path = Path(reset["target"]["path"])
    source.register_file(target_path, reset["target"]["sha256"])
    snapshot_paths = [path for path in reset["source_digests"] if path.startswith("data/snapshots/5LJY/")]
    _require(len(snapshot_paths) == 1, "Unable to identify the 5LJY source snapshot")
    snapshot_path = snapshot_paths[0]
    source.register_file(snapshot_path, reset["source_digests"][snapshot_path])
    target_structure = PDBParser(QUIET=True).get_structure("target", root / target_path)[0]
    _require(set(chain.id for chain in target_structure) == {"A"}, "Reset target must contain only Gc chain A")
    gc_residues = _standard(target_structure["A"])
    gc_sequence = _sequence(gc_residues)
    _require(len(gc_residues) == 374, "Reset target residue count changed")
    candidates = a5_document["candidates"]
    _require(len(candidates) == 1, "Expected one tag-trimmed A5 reference")
    a5 = candidates[0]
    _require(a5["candidate_id"] == plan["positive_control"]["candidate_id"], "A5 reference/control identity mismatch")
    a5_sequence = a5["sequence"]
    _require(sha256_bytes(a5_sequence.encode("ascii")) == a5["sequence_sha256"] == policy["control"]["a5_sequence_sha256"], "A5 reference digest mismatch")
    deposited_models = list(MMCIFParser(QUIET=True).get_structure("5LJY", root / snapshot_path))
    _require(len(deposited_models) == 1, "Expected one deposited 5LJY model")
    rows = _residue_map(gc_residues, a5_sequence, a5["sequence_segments"], deposited_models[0])
    case = {
        "case_id": policy["control"]["case_id"],
        "type": policy["control"]["type"],
        "job_name": policy["control"]["job_name"],
        "site_id": "A5_positive_control_fixed_target",
        "modality": "positive_control",
        "settings": {
            "inputFormat": policy["control"]["input_format"],
            "version": policy["control"]["version"],
            "sequence": gc_sequence + ":" + a5_sequence,
            "useMSA": policy["control"]["use_msa"],
            "numSeeds": policy["control"]["num_seeds"],
            "numSamples": policy["control"]["num_samples"],
            "seed": policy["control"]["seed"],
            "runIpsae": policy["control"]["run_ipsae"],
            "ipsaeInterface": policy["control"]["ipsae_interface"],
            "targetChains": policy["control"]["target_chains"],
            "templateFiles": [policy["target"]["registered_name"]],
            "templateMapping": [policy["control"]["template_mapping"]],
        },
        "input_sha256": policy["target"]["sha256"],
        "cap": {"units": "provider_jobs", "value": 1, "scope": "One fixed-target A5 control; one seed, one sample, no designs and no retries"},
    }
    _assert_case(case, policy)
    _require(len(pose["metrics"]["a5_mapping"]["chains"]) == 2, "A5 deposited domain map is incomplete")
    return {"case": case, "rows": rows, "source": source, "policy": policy, "reset": reset, "a5": a5}


def _file_registered(files, name):
    return any(isinstance(item, str) and (item == name or item.endswith("/" + name)) for item in files)


def _validation_failure_requires_upload(verdict):
    text = json.dumps(verdict, sort_keys=True).lower()
    return "template" in text and any(term in text for term in ("upload", "not found", "register", "missing file"))


def validate_preflight(root, output_dir, policy_path=DEFAULT_POLICY, client=None):
    root = Path(root)
    output_dir = Path(output_dir)
    prepared = prepare_control(root, policy_path)
    case = prepared["case"]
    source = prepared["source"]
    client = client or TamarindClient("https://app.tamarind.bio/api", api_key=os.environ.get("TAMARIND_API_KEY"))
    output_dir.mkdir(parents=True, exist_ok=True)
    upload_record_path = output_dir / "upload.json"
    upload_record = read_json(upload_record_path) if upload_record_path.is_file() else None
    upload_performed = bool(
        upload_record
        and upload_record.get("upload_called") is True
        and upload_record.get("registered") is True
        and upload_record.get("sha256") == case["input_sha256"]
    )
    residue_map_path = output_dir / "control_residue_map.tsv"
    atomic_write(residue_map_path, _residue_map_tsv(prepared["rows"]))
    created = utc_now()
    schema = client.request("GET", "/tools/boltz/schema").json()
    schema_path = output_dir / "boltz_schema.json"
    write_json(schema_path, {"retrieved_utc": created, "schema": schema})
    starting_ledger = ledger_snapshots(client)
    files = client.request("GET", "/files").json()
    target_registered = _file_registered(files, case["settings"]["templateFiles"][0])
    absent, existing = _absent_job(client, case["job_name"])
    _require(absent, "Fixed-target control job name already exists: " + case["job_name"])
    verdict = client.request("POST", "/validate-job", payload={"type": case["type"], "settings": case["settings"], "jobName": case["job_name"]}).json()
    valid = bool(verdict.get("valid") and not verdict.get("unrecognized_settings") and verdict.get("normalized"))
    normalized = verdict.get("normalized") if valid else None
    if valid:
        _assert_normalized(case, normalized)
    requested = verdict.get("quota", {}).get("requested", 1)
    _require(not valid or requested == 1, "Fixed-target control expands beyond one provider job")
    digest = canonical_digest({"type": case["type"], "settings": normalized}) if valid else None
    still_absent, _ = _absent_job(client, case["job_name"])
    _require(still_absent, "Fixed-target control job appeared during validation")
    ending_ledger = ledger_snapshots(client)
    validation_path = output_dir / "validation.json"
    write_json(validation_path, {
        "schema_version": 1,
        "created_utc": created,
        "case_id": case["case_id"],
        "job_name_absent_before_and_after_validation": still_absent,
        "target_file_registered": target_registered,
        "validation": scrub_account(redact(verdict)),
        "normalized_settings_redacted": scrub_account(normalized),
        "normalized_request_digest": digest,
        "requested_provider_jobs": requested,
        "upload_called": False,
        "submission_called": False,
        "provider_compute_jobs_created": 0,
    })
    request_path = output_dir / "request_draft.json"
    write_json(request_path, {
        "schema_version": 1,
        **case,
        "created_utc": created,
        "approved": False,
        "live_submitted": False,
        "submission_attempts": 0,
        "provider_compute_jobs_created": 0,
        "residue_map": {"path": residue_map_path.as_posix(), "sha256": sha256_file(residue_map_path)},
        "validation": {"path": validation_path.as_posix(), "sha256": sha256_file(validation_path)},
    })
    status = "validated_pending_explicit_user_approval" if valid else (
        "not_ready_requires_explicit_upload_approval" if _validation_failure_requires_upload(verdict) else "not_ready_validation_failed"
    )
    output_case = dict(case)
    output_case.update({
        "created_utc": created,
        "job_name_absent_before_validation": absent,
        "existing_job": scrub_account(existing),
        "validation": scrub_account(redact(verdict)),
        "normalized_settings_redacted": scrub_account(normalized),
        "normalized_request_digest": digest,
        "requested_provider_jobs": requested,
        "approved": False,
        "approval_status": "pending_explicit_user_approval" if valid else "not_ready",
        "live_submitted": False,
        "submission_attempts": 0,
        "provider_compute_jobs_created": 0,
        "request_path": request_path.as_posix(),
        "request_sha256": sha256_file(request_path),
        "validation_path": validation_path.as_posix(),
        "validation_sha256": sha256_file(validation_path),
    })
    package = {
        "schema_version": 1,
        "package_id": "STAGE3-FIXED-TARGET-A5-CONTROL-001",
        "created_utc": created,
        "status": status,
        "approval_ready": valid,
        "approved": False,
        "live_submitted": False,
        "submission_attempts": 0,
        "provider_compute_jobs_created": 0,
        "target_file_registered": target_registered,
        "upload_required": not target_registered,
        "upload_performed": upload_performed,
        "upload_record": {"path": upload_record_path.as_posix(), "sha256": sha256_file(upload_record_path)} if upload_performed else None,
        "cases": [output_case],
        "total_cap": {
            "units": "provider_jobs", "value": 1, "requested_provider_jobs": requested,
            "seeds": 1, "samples": 1, "raw_designs": 0, "retries": 0,
            "scope": "One fixed-target Boltz A5 control; no designs, candidate predictions, retries, or submission CSV",
        },
        "package_normalized_digest": canonical_digest([{
            "case_id": case["case_id"], "type": case["type"], "job_name": case["job_name"],
            "normalized_request_digest": digest,
        }]),
        "policy": {"path": Path(policy_path).as_posix(), "sha256": sha256_file(root / policy_path)},
        "target": prepared["reset"]["target"],
        "a5_sequence_sha256": prepared["a5"]["sequence_sha256"],
        "residue_map": {"path": residue_map_path.as_posix(), "sha256": sha256_file(residue_map_path)},
        "schema": {"path": schema_path.as_posix(), "sha256": sha256_file(schema_path)},
        "starting_ledger": starting_ledger,
        "ending_ledger": ending_ledger,
        "settled_billing": "unknown",
        "source_digests": dict(sorted(source.digests.items())),
        "source_unchanged": True,
        "caveats": prepared["policy"]["caveat_ledger"] + [
            "Any approved template upload preceded this validation; validation itself created no compute job and did not submit a request.",
            "A normalized request is not scientific or execution approval.",
        ],
    }
    package_path = output_dir / "preflight_package.json"
    write_json(package_path, package)
    handoff = {
        "schema_version": 1,
        "created_utc": created,
        "status": status,
        "approval_ready": valid,
        "live_submitted": False,
        "provider_compute_jobs_created": 0,
        "package": {"path": package_path.as_posix(), "sha256": sha256_file(package_path), "package_normalized_digest": package["package_normalized_digest"]},
        "total_cap": package["total_cap"],
        "upload_required": package["upload_required"],
        "current_action": "Review the exact normalized request, target and A5 digests, upload requirement, and total cap. No upload or provider submission is authorized by this preflight.",
        "provider_submission": "Not authorized. If validation requires registration first, request explicit upload-only approval; do not substitute another target or predictor.",
        "source_unchanged": True,
    }
    handoff_path = output_dir / "handoff.json"
    write_json(handoff_path, handoff)
    source.assert_unchanged()
    return package


def main(argv=None):
    parser = argparse.ArgumentParser(prog="stage3.fixed_target_control", description="Validate the fixed-target Boltz A5 control without upload or submission")
    parser.add_argument("--root", default=".")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--policy", default=DEFAULT_POLICY)
    args = parser.parse_args(argv)
    try:
        package = validate_preflight(args.root, args.output_dir, args.policy)
    except (RealIntegrationError, ProviderError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage3.fixed_target_control: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps({
        "status": package["status"],
        "approval_ready": package["approval_ready"],
        "package_normalized_digest": package["package_normalized_digest"],
        "upload_required": package["upload_required"],
        "provider_compute_jobs_created": package["provider_compute_jobs_created"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
