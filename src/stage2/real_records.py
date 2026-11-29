import hashlib
import json
from pathlib import Path

from stage1.util import sha256_file
from stage2.candidates import build_candidate_record


class RealIntegrationError(RuntimeError):
    pass


def _require(condition, message):
    if not condition:
        raise RealIntegrationError(message)


def _resolve(root, relative):
    path = Path(relative)
    if path.is_absolute() or ".." in path.parts:
        raise RealIntegrationError("Source paths must remain inside the project root")
    return root / path


class SourceDocuments:
    def __init__(self, root):
        self.root = Path(root)
        self.digests = {}

    def load(self, relative):
        path = _resolve(self.root, relative)
        payload = path.read_bytes()
        self.digests[Path(relative).as_posix()] = hashlib.sha256(payload).hexdigest()
        try:
            return json.loads(payload)
        except json.JSONDecodeError as error:
            raise RealIntegrationError("Invalid source JSON: " + str(relative)) from error

    def register_file(self, relative, expected_digest=None):
        path = _resolve(self.root, relative)
        actual = sha256_file(path)
        self.digests[Path(relative).as_posix()] = actual
        if expected_digest is not None:
            _require(actual == expected_digest, "Archive digest mismatch: " + str(relative))
        return actual

    def assert_unchanged(self):
        for relative, expected in self.digests.items():
            _require(sha256_file(_resolve(self.root, relative)) == expected, "Source changed during integration: " + relative)


def _indexed(source, run_dir, pattern, key):
    result = {}
    for path in sorted((_resolve(source.root, run_dir)).glob(pattern)):
        relative = path.relative_to(source.root).as_posix()
        document = source.load(relative)
        if document.get(key):
            result[document[key]] = (relative, document)
    return result


def _metrics(candidate, analysis):
    metrics = {
        "proteinmpnn_nll_loss": candidate["nll_loss"],
        "proteinmpnn_overall_confidence": candidate["overall_confidence"],
        "proteinmpnn_sequence_recovery": candidate["sequence_recovery"],
        "proteinmpnn_charged_fraction": candidate["charged_fraction"],
        "proteinmpnn_hydrophobic_fraction": candidate["hydrophobic_fraction"],
        "proteinmpnn_longest_homopolymer": candidate["longest_homopolymer"],
        "proteinmpnn_max_single_residue_fraction": candidate["maximum_single_residue_fraction"],
        "chai_minimum_binder_target_distance_angstrom": analysis["minimum_binder_target_distance_angstrom"],
        "chai_binder_target_pairs_below_2_angstrom": analysis["binder_target_pairs_below_2_angstrom"],
        "chai_hotspot_nearest_distances_angstrom": {
            str(item["position"]): item["nearest_binder_distance_angstrom"]
            for item in analysis["hotspots"]
        },
    }
    for name, value in analysis["metrics"].items():
        metrics["chai_" + name] = value
    return metrics


def adapt_candidate_records(source, run_dir, target_config_path, policy):
    run_path = Path(run_dir)
    candidates_path = run_path / "candidates.json"
    summary_path = run_path / "chai_analysis_summary.json"
    mpnn_record_path = run_path / "proteinmpnn_live_record.json"
    mpnn_approval_path = run_path / "proteinmpnn_normalized_approval.json"
    backbone_path = run_path / "backbone_analysis.json"
    candidates = source.load(candidates_path)
    summary = source.load(summary_path)
    mpnn_record = source.load(mpnn_record_path)
    mpnn_approval = source.load(mpnn_approval_path)
    backbone = source.load(backbone_path)
    target_config = source.load(target_config_path)
    live_records = _indexed(source, run_path, "chai_*_live_record.json", "candidate_id")
    approvals = _indexed(source, run_path, "chai_*_corrected_approval.json", "candidate_id")

    expected_target = policy["scope"]["target"]
    hotspot_validation = target_config["hotspot_validation"]
    _require(target_config["target_sha256"] == expected_target["sha256"], "Stage 1 target digest differs from policy")
    _require(target_config["input_provenance"]["evaluation_target_sha256"] == expected_target["sha256"], "Evaluation target digest mismatch")
    _require(hotspot_validation["all_decision_required_hotspots_present_with_observed_coordinates"] is True, "Target hotspot coordinates are not verified")
    _require(hotspot_validation["status"] == "provisional_verified", "Target hotspot validation is not provisional_verified")
    _require(mpnn_record["live_submitted"] is True, "ProteinMPNN record is not a live observation")
    _require(mpnn_record["terminal_job"]["JobStatus"] == "Complete", "ProteinMPNN job is not complete")
    _require(mpnn_record["cap_status"] == "within_cap", "ProteinMPNN cap was not respected")
    _require(mpnn_approval["approved"] is True, "ProteinMPNN approval is absent")
    _require(mpnn_approval["job_name"] == mpnn_record["terminal_job"]["JobName"], "ProteinMPNN approval job mismatch")
    _require(mpnn_approval["normalized_request_digest"] == mpnn_record["request_digest"], "ProteinMPNN request digest mismatch")
    _require(mpnn_approval["input_sha256"] == mpnn_record["input_sha256"], "ProteinMPNN input digest mismatch")
    _require(backbone["result_archive"]["backbone_pdb_sha256"] == mpnn_record["input_sha256"], "Backbone digest mismatch")
    _require(candidates["source"]["archive_sha256"] == mpnn_record["output_inventory"]["archive_sha256"], "ProteinMPNN archive digest mismatch")
    source.register_file(mpnn_record["output_inventory"]["archive_path"], mpnn_record["output_inventory"]["archive_sha256"])

    records = []
    for candidate in candidates["candidates"]:
        candidate_id = candidate["candidate_id"]
        sequence = candidate["sequence"]
        sequence_digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
        _require(candidate["sha256"] == sequence_digest, "Sequence digest mismatch: " + candidate_id)
        _require(candidate["source_backbone_sha256"] == mpnn_record["input_sha256"], "Candidate backbone mismatch: " + candidate_id)
        _require(candidate["source_job"] == mpnn_record["terminal_job"]["JobName"], "Candidate ProteinMPNN job mismatch: " + candidate_id)
        _require(candidate["bare_sequence"] and candidate["single_chain"] and candidate["standard_alphabet"], "Candidate sequence format failed: " + candidate_id)
        _require(len(sequence) == candidate["length"], "Candidate length mismatch: " + candidate_id)
        _require(candidate_id in live_records and candidate_id in approvals, "Missing Chai provenance: " + candidate_id)
        live_path, live = live_records[candidate_id]
        approval_path, approval = approvals[candidate_id]
        analysis_path = Path(live["output_inventory"]["analysis_path"])
        individual_analysis = source.load(analysis_path)
        analysis = summary["analyses"][candidate_id]
        _require(individual_analysis == analysis, "Summary and individual Chai analyses differ: " + candidate_id)
        _require(analysis["archive_and_member_digests_verified"] is True, "Chai analysis is not digest verified: " + candidate_id)
        _require(analysis["candidate_id"] == candidate_id, "Chai analysis candidate mismatch")
        _require(analysis["binder_residue_count"] == len(sequence), "Chai binder length mismatch: " + candidate_id)
        _require(live["live_submitted"] is True, "Chai record is not a live observation: " + candidate_id)
        _require(live["terminal_job"]["JobStatus"] == "Complete", "Chai job is not complete: " + candidate_id)
        _require(live["cap_status"] == "within_cap", "Chai cap was not respected: " + candidate_id)
        _require(live["submission"]["job_name"] == live["terminal_job"]["JobName"], "Chai stored job mismatch: " + candidate_id)
        _require(live["input_sha256"] == sequence_digest, "Chai input sequence mismatch: " + candidate_id)
        _require(live["approval_id"] == approval["approval_id"], "Chai approval mismatch: " + candidate_id)
        _require(live["request_digest"] == approval["normalized_request_digest"], "Chai request digest mismatch: " + candidate_id)
        _require(approval["approved"] is True and approval["live_submitted"] is True, "Chai approval is not active: " + candidate_id)
        _require(approval["candidate_sha256"] == sequence_digest, "Chai approval sequence mismatch: " + candidate_id)
        _require(approval["job_name"] == live["terminal_job"]["JobName"], "Chai approval job mismatch: " + candidate_id)
        _require(approval["target_reference_sha256"] == candidates["source"]["target_reference_sequence_sha256"], "Chai target reference mismatch: " + candidate_id)
        _require(live["normalized_settings_redacted"]["sequence"].rsplit(":", 1)[-1] == sequence, "Chai normalized binder mismatch: " + candidate_id)
        source.register_file(live["output_inventory"]["archive_path"], live["output_inventory"]["archive_sha256"])

        state = "weak" if analysis["status"].startswith("do_not_promote") else "completed"
        evaluations = {
            "complex_prediction": {
                "evidence_status": "real_observed",
                "state": state,
                "job_name": live["terminal_job"]["JobName"],
                "approval_id": approval["approval_id"],
                "normalized_request_digest": approval["normalized_request_digest"],
                "analysis_path": analysis_path.as_posix(),
                "analysis_sha256": source.digests[analysis_path.as_posix()],
                "archive_path": live["output_inventory"]["archive_path"],
                "archive_sha256": live["output_inventory"]["archive_sha256"],
                "single_seed_single_sample": True,
            },
            "intended_epitope_check": {
                "evidence_status": "computed_provisional",
                "state": state,
                "hotspots": analysis["hotspots"],
                "source_decision": analysis["status"],
            },
        }
        caveats = [item for item in candidates["caveats"] if item != "No complex or binder-alone structure prediction has been run yet."]
        caveats.extend(candidate["liability_flags"])
        caveats.extend([
            analysis["interpretation"],
            "Source analysis decision: " + analysis["status"] + ". Policy eligibility is not scientific promotion.",
            "Complex prediction used one seed and one sample; this is not independent validation.",
            "Complex predictions have completed; A5, reversed-sequence decoy, and binder-alone controls remain unresolved.",
        ])
        record = build_candidate_record(
            candidate_id=candidate_id,
            sequence=sequence,
            policy=policy,
            provenance={
                "run_id": run_path.name,
                "source_path": candidates_path.as_posix(),
                "input_sha256": candidate["source_backbone_sha256"],
                "output_sha256": sequence_digest,
                "output_digest_kind": "sequence_ascii_sha256",
                "sequence_archive_path": candidates["source"]["result_archive"],
                "sequence_archive_sha256": candidates["source"]["archive_sha256"],
                "mpnn_live_record": mpnn_record_path.as_posix(),
                "chai_live_record": live_path,
                "chai_approval": approval_path,
            },
            provider={
                "used": True,
                "job_authorized": mpnn_approval["approved"] is True,
                "within_spend_cap": mpnn_record["cap_status"] == "within_cap",
                "job_name": mpnn_record["terminal_job"]["JobName"],
                "approval_id": mpnn_approval["approval_id"],
                "normalized_request_digest": mpnn_approval["normalized_request_digest"],
            },
            work_completed="ProteinMPNN designed this real sequence from the verified RFdiffusion backbone, and the named Chai job completed one target–binder complex prediction.",
            evidence_status="real_observed",
            target_coordinates_verified=True,
            evaluations=evaluations,
            metrics=_metrics(candidate, analysis),
            unknowns=[
                "A5, reversed-sequence decoy, and binder-alone control outcomes remain unresolved.",
                "Expression, experimental binding, affinity, specificity, and viral neutralisation remain unknown.",
            ],
            caveats=caveats,
        )
        record["source_evidence_status"] = candidate["evidence_status"]
        record["source_promotion"] = {
            "promoted": candidate_id in summary["promoted_candidates"],
            "candidate_status": analysis["status"],
            "summary_status": summary["status"],
        }
        records.append(record)
    metadata = {
        "source_directory": run_path.as_posix(),
        "source_summary_status": summary["status"],
        "source_promoted_candidates": summary["promoted_candidates"],
        "source_digests": dict(sorted(source.digests.items())),
        "candidate_count": len(records),
    }
    return records, metadata
