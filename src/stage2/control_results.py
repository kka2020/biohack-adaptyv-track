import copy
from pathlib import Path

from stage2.real_records import RealIntegrationError, SourceDocuments, _require


def _job(source, live_path, approval_path):
    live = source.load(live_path)
    approval = source.load(approval_path)
    analysis_path = Path(live["output_inventory"]["analysis_path"])
    analysis = source.load(analysis_path)
    _require(live["live_submitted"] is True, "Control record is not a live observation")
    _require(live["cap_status"] == "within_cap", "Control cap was not respected")
    _require(live["terminal_job"]["JobStatus"] == "Complete", "Control job is not complete")
    _require(live["submission"]["job_name"] == live["terminal_job"]["JobName"], "Control stored job mismatch")
    _require(live["approval_id"] == approval["approval_id"], "Control approval mismatch")
    _require(live["request_digest"] == approval["normalized_request_digest"], "Control request digest mismatch")
    _require(approval["approved"] is True and approval["live_submitted"] is True, "Control approval is not active")
    _require(approval["job_name"] == live["terminal_job"]["JobName"], "Control approval job mismatch")
    _require(analysis["archive_and_member_digests_verified"] is True, "Control analysis is not digest verified")
    source.register_file(live["output_inventory"]["archive_path"], live["output_inventory"]["archive_sha256"])
    provenance = {
        "job_name": live["terminal_job"]["JobName"],
        "approval_id": approval["approval_id"],
        "normalized_request_digest": approval["normalized_request_digest"],
        "analysis_path": analysis_path.as_posix(),
        "analysis_sha256": source.digests[analysis_path.as_posix()],
        "archive_path": live["output_inventory"]["archive_path"],
        "archive_sha256": live["output_inventory"]["archive_sha256"],
    }
    return live, analysis, provenance


def adapt_control_results(source, run_dir):
    run_dir = Path(run_dir)
    candidates = source.load(run_dir / "candidates.json")
    candidate = next(item for item in candidates["candidates"] if item["candidate_id"] == "gc_mpnn_001")
    a5_live, a5, a5_provenance = _job(
        source,
        run_dir / "a5_control_live_record.json",
        run_dir / "a5_control_normalized_approval.json",
    )
    decoy_live, decoy, decoy_provenance = _job(
        source,
        run_dir / "decoy_001_live_record.json",
        run_dir / "decoy_001_normalized_approval.json",
    )
    monomer_live, monomer, monomer_provenance = _job(
        source,
        run_dir / "monomer_001_live_record.json",
        run_dir / "monomer_001_corrected_v2_approval.json",
    )
    _require(a5_live["normalized_settings_redacted"]["runIpsae"] is True, "A5 control did not run ipSAE")
    _require(decoy_live["normalized_settings_redacted"]["runIpsae"] is True, "Decoy did not run ipSAE")
    _require(monomer_live["normalized_settings_redacted"]["runIpsae"] is False, "Monomer unexpectedly ran ipSAE")
    _require(decoy_live["normalized_settings_redacted"]["sequence"].rsplit(":", 1)[-1] == candidate["sequence"][::-1], "Decoy is not the reversed candidate sequence")
    _require(monomer_live["normalized_settings_redacted"]["sequence"] == candidate["sequence"], "Monomer sequence differs from candidate")
    _require(monomer["candidate_id"] == candidate["candidate_id"], "Monomer candidate identity mismatch")
    return {
        "A5_control": {
            "evidence_status": "real_observed_analysis_with_provisional_interpretation",
            "state": "weak" if a5["control_passed"] is False else "completed",
            "status": a5["status"],
            "control_passed": a5["control_passed"],
            "pipeline_usable_for_candidate_ranking": a5["pipeline_usable_for_candidate_ranking"],
            "physical_pose_present": a5["physical_pose_present_by_provisional_50_percent_rule"],
            "footprint_coverage_within_10_angstrom": a5["footprint_coverage_within_10_angstrom"],
            "metrics": copy.deepcopy(a5["metrics"]),
            "interpretation": a5["interpretation"],
            "provenance": a5_provenance,
        },
        "reversed_sequence_decoy": {
            "evidence_status": "real_observed_analysis_with_provisional_interpretation",
            "state": "weak" if decoy["expected_decoy_result_observed"] else "completed",
            "status": decoy["status"],
            "expected_decoy_result_observed": decoy["expected_decoy_result_observed"],
            "experimental_negative": decoy["experimental_negative"],
            "metrics": copy.deepcopy(decoy["metrics"]),
            "interpretation": decoy["control_interpretation"],
            "provenance": decoy_provenance,
        },
        "binder_alone": {
            "evidence_status": "real_observed_analysis_with_provisional_interpretation",
            "state": "completed" if monomer["status"].startswith("monomer_fold_plausible") else "weak",
            "status": monomer["status"],
            "candidate_id": monomer["candidate_id"],
            "metrics": copy.deepcopy(monomer["metrics"]),
            "self_consistency_ca_rmsd_angstrom": monomer["self_consistency_ca_rmsd_angstrom"],
            "interpretation": monomer["interpretation"],
            "provenance": monomer_provenance,
        },
    }


def apply_control_matrix(matrix, controls):
    _require(matrix["predeclared_before_control_result_review"] is True, "Control matrix was not predeclared")
    _require(matrix["control_results_read"] is False, "Control matrix already contains observed outcomes")
    interpreted = copy.deepcopy(controls)
    a5 = interpreted["A5_control"]
    a5_index = 1 if a5["control_passed"] is False else 0
    a5["selected_matrix_outcome"] = copy.deepcopy(matrix["controls"]["A5_control"]["outcomes"][a5_index])
    decoy = interpreted["reversed_sequence_decoy"]
    decoy_index = 1 if decoy["expected_decoy_result_observed"] else 0
    decoy["selected_matrix_outcome"] = copy.deepcopy(matrix["controls"]["reversed_sequence_decoy"]["outcomes"][decoy_index])
    monomer = interpreted["binder_alone"]
    monomer_index = 0 if monomer["status"].startswith("monomer_fold_plausible") else 1
    monomer["selected_matrix_outcome"] = copy.deepcopy(matrix["controls"]["binder_alone"]["outcomes"][monomer_index])
    failed = a5["control_passed"] is False or not a5["pipeline_usable_for_candidate_ranking"]
    return {
        "schema_version": 1,
        "status": "control_failed_no_candidate_submission" if failed else "controls_reviewed_no_automatic_promotion",
        "controls": interpreted,
        "candidate_submission_recommended": False,
        "candidate_promotion_blocked_by_failed_control": failed,
        "pipeline_usable_for_candidate_ranking": a5["pipeline_usable_for_candidate_ranking"],
        "candidate_tiers_changed": False,
        "new_provider_jobs_requested": False,
        "next_action": "Review the A5 physical-pose versus zero-confidence discrepancy before new designs or candidate submission; do not resubmit completed jobs.",
        "calibration_discrepancy": {
            "physical_pose_present": a5["physical_pose_present"],
            "ipSAE": a5["metrics"]["ipSAE_AB"],
            "cause": "unresolved",
            "interpretation": "Physical A5 contact coexists with zero interface confidence. This is not proof of a wrong pose, a broken ipSAE implementation, or candidate non-binding.",
        },
    }
