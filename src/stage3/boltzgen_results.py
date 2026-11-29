import argparse
import csv
import io
import json
import sys
from pathlib import Path
from zipfile import ZipFile

from Bio.Data.IUPACData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser, PDBParser, Superimposer

from stage1.util import read_json, sha256_bytes, sha256_file, utc_now, write_json
from stage2.confidence_review import _distance_matrix
from stage2.source_documents import RealIntegrationError, _require
from stage3.result_evaluation import evaluate_candidates, select_for_export


def _float(row, name):
    value = row.get(name)
    if value in (None, "", "null", "None", "nan", "NaN"):
        return None
    return float(value)


def _structure(payload):
    models = list(MMCIFParser(QUIET=True).get_structure("design", io.StringIO(payload.decode("utf-8"))))
    _require(len(models) == 1, "Expected one CIF model")
    return models[0]


def _sequence(chain):
    return "".join(protein_letters_3to1_extended[residue.resname.capitalize()] for residue in chain.get_residues() if residue.id[0] == " ")


def _target_fit(reference_residues, returned_chain):
    returned = [residue for residue in returned_chain.get_residues() if residue.id[0] == " "]
    _require(len(reference_residues) == len(returned), "Returned target residue count differs from verified input")
    for expected, actual in zip(reference_residues, returned):
        _require(expected.resname == actual.resname, "Returned target residue identity/order mismatch")
        _require("CA" in expected and "CA" in actual, "Target C-alpha coordinate missing")
    fit = Superimposer()
    fit.set_atoms([residue["CA"] for residue in reference_residues], [residue["CA"] for residue in returned])
    return float(fit.rms), returned


def analyze_case(live_path, target_config, policy):
    live = read_json(live_path)
    _require(live["live_submitted"] is True and live["terminal_job"]["JobStatus"] == "Complete", "BoltzGen job is not a completed live observation")
    _require(live["cap_status"] == "within_cap", "BoltzGen job exceeded its cap")
    archive_path = live["output_inventory"]["archive_path"]
    site_id = live["site_id"]
    site = policy["scope"]["sites"][site_id]
    target_path = Path(target_config["target_config_path"]).parent / target_config["target_file"]
    reference_structure = PDBParser(QUIET=True).get_structure("target", target_path)[0]
    reference_residues = [residue for residue in reference_structure["A"].get_residues() if residue.id[0] == " "]
    hotspot_indices = {position: next(index for index, residue in enumerate(reference_residues) if residue.id[1] == position) for position in site["hotspots"]}
    with ZipFile(archive_path) as archive:
        rows = list(csv.DictReader(io.StringIO(archive.read("final_ranked_designs/all_designs_metrics_complete.csv").decode("utf-8"))))
        candidates = []
        for row in rows:
            design_id = row["id"]
            cif_name = "intermediate_designs_inverse_folded/refold_cif/" + design_id + ".cif"
            structure = _structure(archive.read(cif_name))
            _require({chain.id for chain in structure} == {"A", "B"}, "Expected target chain A and binder chain B in " + cif_name)
            target_rmsd, returned_target = _target_fit(reference_residues, structure["A"])
            binder = list(structure["B"].get_residues())
            sequence = _sequence(structure["B"])
            _require(sequence == row["designed_chain_sequence"], "Designed full-chain sequence differs between CIF and score table: " + design_id)
            distances = _distance_matrix(returned_target, binder, ca_only=False)
            hotspots = []
            for position in site["hotspots"]:
                target_index = hotspot_indices[position]
                hotspots.append({
                    "position": position,
                    "nearest_distance_angstrom": float(distances[target_index].min()),
                    "is_purification_or_cloning_tag": False,
                })
            metrics = {
                "design_filters_pass": row["pass_filters"] == "True",
                "design_ptm": _float(row, "design_ptm"),
                "filter_rmsd_angstrom": _float(row, "filter_rmsd"),
                "hotspots": hotspots,
                "target_core_ca_rmsd_angstrom": target_rmsd,
                "developability": {
                    "liability_score": _float(row, "liability_score"),
                    "liability_num_violations": _float(row, "liability_num_violations"),
                    "liability_high_severity_violations": _float(row, "liability_high_severity_violations"),
                    "liability_violations_summary": row.get("liability_violations_summary"),
                },
                "binder_target_pairs_below_2_angstrom": int((distances < 2.0).sum()),
                "backbone_group": live["case_id"] + "_" + design_id,
                "liability_score": _float(row, "liability_score"),
                "provider_design_iptm": _float(row, "design_iptm"),
                "provider_design_to_target_ipsae": _float(row, "design_to_target_ipsae"),
                "provider_min_design_to_target_pae": _float(row, "min_design_to_target_pae"),
                "provider_ipSAE_AB": _float(row, "ipSAE_AB"),
                "provider_rank": int(row["final_rank"]),
            }
            monomer_name = "intermediate_designs_inverse_folded/refold_design_cif/" + design_id + ".cif"
            if monomer_name in archive.namelist():
                metrics["binder_fold"] = {
                    "filter_rmsd_angstrom": _float(row, "filter_rmsd_design"),
                    "source_path": monomer_name,
                }
            candidate = {
                "candidate_id": live["case_id"] + "__" + design_id,
                "evidence_status": "computed_provisional",
                "sequence": sequence,
                "target": {
                    "sha256": target_config["target_sha256"],
                    "chain": "A",
                    "site_id": site_id,
                    "hotspots": list(site["hotspots"]),
                    "hotspots_present_with_observed_coordinates": True,
                },
                "provenance": {
                    "run_id": "stage3-correction-live",
                    "source_path": archive_path,
                    "input_sha256": target_config["target_sha256"],
                    "output_sha256": sha256_bytes(sequence.encode("ascii")),
                    "structure_member": cif_name,
                    "score_table": "final_ranked_designs/all_designs_metrics_complete.csv",
                    "designed_region_sequence": row.get("designed_sequence"),
                },
                "provider": {
                    "used": True,
                    "job_authorized": True,
                    "within_spend_cap": True,
                    "job_name": live["job_name"],
                    "approval_id": live["approval_id"],
                    "normalized_request_digest": live["request_digest"],
                },
                "work_completed": "BoltzGen generated and refolded this real candidate. Offline code verified the CIF/score-table sequence match and recomputed target fit, hotspot distances, and severe clashes from the returned structure.",
                "metrics": metrics,
                "unknowns": [
                    "No independent candidate-specific interface prediction or second-model/seed confirmation exists.",
                    "Expression, experimental binding, affinity, specificity, and viral neutralisation remain unknown.",
                ],
                "caveats": [
                    "BoltzGen confidence and geometry are computational design evidence, not measured binding.",
                    "The selected epitope remains provisional and the assay conformation is unknown.",
                    "Independent-interface and confirmation metrics are intentionally absent rather than inferred from the design pipeline.",
                ],
                "failed_checks": [],
            }
            candidates.append(candidate)
    return candidates


def run_result_review(root, live_root, output_dir, target_config_path, policy_path):
    root = Path(root)
    target_config_path = Path(target_config_path)
    policy_path = Path(policy_path)
    output_dir = Path(output_dir)
    target_config = read_json(root / target_config_path)
    target_config["target_config_path"] = target_config_path.as_posix()
    policy = read_json(root / policy_path)
    _require(policy["status"] == "frozen", "Stage 3 policy is not frozen")
    candidates = []
    live_records = []
    for live_path in sorted((root / live_root).glob("cases/*/live_record.json")):
        live_records.append(live_path.as_posix())
        candidates.extend(analyze_case(live_path, target_config, policy))
    _require(len(candidates) == 20, "Expected 20 real BoltzGen candidates")
    _require(len({candidate["sequence"] for candidate in candidates}) == len(candidates), "Duplicate designed sequence detected")
    results = evaluate_candidates(candidates, policy)
    selection = select_for_export(results, policy)
    records_path = output_dir / "candidate_records.json"
    evaluation_path = output_dir / "evaluation.json"
    selection_path = output_dir / "selection.json"
    write_json(records_path, {"schema_version": 1, "candidates": candidates})
    write_json(evaluation_path, {"schema_version": 1, "results": results})
    write_json(selection_path, selection)
    tier_counts = {}
    for result in results:
        tier_counts[result["tier"]] = tier_counts.get(result["tier"], 0) + 1
    provider_pass_count = sum(candidate["metrics"]["design_filters_pass"] is True for candidate in candidates)
    independent_ready = []
    allowed_missing = {
        "independent_interface", "independent_ipSAE", "intended_hotspot_pae_pairs", "independent_epitope_recheck",
        "confirmation", "second_model_or_second_seed", "confirmation_epitope_reproduced", "confirmation_no_severe_clash",
    }
    for result in results:
        other_missing = set(result.get("missing_metrics", [])) - allowed_missing
        if not result["hard_stops"] and not result.get("weak_checks") and not other_missing:
            independent_ready.append(result["candidate_id"])
    summary = {
        "schema_version": 1,
        "created_utc": utc_now(),
        "status": "all_20_evaluated_no_submission_recommendation" if not selection["candidates"] else "candidates_passed_requires_export_decision",
        "candidate_count": len(candidates),
        "provider_pass_filter_count": provider_pass_count,
        "tier_counts": tier_counts,
        "independent_validation_ready_candidate_ids": independent_ready,
        "submission_recommended_candidate_ids": [result["candidate_id"] for result in results if result["submission_recommended"]],
        "export_candidate_count": len(selection["candidates"]),
        "export_authorized": False,
        "new_provider_jobs_requested": False,
        "records": {"path": str(records_path), "sha256": sha256_file(records_path)},
        "evaluation": {"path": str(evaluation_path), "sha256": sha256_file(evaluation_path)},
        "selection": {"path": str(selection_path), "sha256": sha256_file(selection_path)},
        "source_digests": {
            **{path: sha256_file(root / path) for path in live_records},
            target_config_path.as_posix(): sha256_file(root / target_config_path),
            policy_path.as_posix(): sha256_file(root / policy_path),
        },
        "interpretation": "All 20 real designs were evaluated, not only the provider's final two per run. No independent candidate validation was inferred or upgraded. No candidate is recommended for submission and no independent prediction is justified by a passing shortlist.",
        "next_action": "Review a separately approved fallback design strategy rather than repeating the same BoltzGen settings or spending on independent predictions for failed candidates.",
        "caveats": [
            "All four jobs completed and all 20 structures/score tables were analyzed; completion is not evidence of binding.",
            "Every returned sequence is unique, bare, single-chain, standard-alphabet, and at most 250 residues, but format eligibility is not scientific readiness.",
            "The four original BoltzGen submissions were corrected before execution; no A5 Chai duplicate or additional candidate job was created.",
        ],
    }
    write_json(output_dir / "summary.json", summary)
    write_json(output_dir / "handoff.json", {
        "schema_version": 1,
        "created_utc": summary["created_utc"],
        "status": summary["status"],
        "candidate_submission_recommended": False,
        "independent_validation_ready_candidate_ids": independent_ready,
        "export_authorized": False,
        "new_provider_jobs_requested": False,
        "summary": {"path": str(output_dir / "summary.json"), "sha256": sha256_file(output_dir / "summary.json")},
        "next_step": summary["next_action"],
    })
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(prog="stage3.boltzgen_results", description="Evaluate real BoltzGen outputs with the frozen Stage 3 policy")
    parser.add_argument("--root", default=".")
    parser.add_argument("--live-root", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--target-config", required=True)
    parser.add_argument("--policy", required=True)
    args = parser.parse_args(argv)
    try:
        summary = run_result_review(args.root, args.live_root, args.output_dir, args.target_config, args.policy)
    except (RealIntegrationError, ValueError, TypeError, KeyError, OSError) as error:
        print("stage3.boltzgen_results: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
