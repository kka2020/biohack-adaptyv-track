import argparse
import hashlib
import io
import json
import sys
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import numpy as np
from Bio.Data.IUPACData import protein_letters_3to1_extended
from Bio.PDB import PDBParser

from stage1.util import sha256_file, utc_now, write_json
from stage2.source_documents import RealIntegrationError, SourceDocuments, _require


CASE_PREFIXES = ("a5_control", "chai_001", "chai_002", "decoy_001")
MODEL_STEM = "pred.model_idx_1"
SCORES_NAME = "scores.model_idx_1.json"


def _rounded(value):
    return None if value is None else round(float(value), 6)


def _fasta(text):
    sequences = {}
    name = None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line.split("name=", 1)[-1].strip()
            _require(name and name not in sequences, "Invalid or duplicate FASTA chain name")
            sequences[name] = ""
        else:
            _require(name is not None, "FASTA sequence precedes its header")
            sequences[name] += line.strip()
    _require(set(sequences) == {"A", "B"}, "Expected exactly FASTA chains A and B")
    return sequences


def _pdb_chains(payload):
    structure = PDBParser(QUIET=True).get_structure("chai", io.StringIO(payload.decode("ascii")))
    models = list(structure)
    _require(len(models) == 1, "Expected one PDB model")
    chains = {chain.id: list(chain.get_residues()) for chain in models[0]}
    _require(set(chains) == {"A", "B"}, "Expected exactly PDB chains A and B")
    sequences = {}
    for name, residues in chains.items():
        _require(residues, "Empty PDB chain: " + name)
        try:
            sequences[name] = "".join(protein_letters_3to1_extended[residue.resname.capitalize()] for residue in residues)
        except KeyError as error:
            raise RealIntegrationError("Non-standard PDB residue prevents sequence alignment: " + str(error)) from error
    return chains, sequences


def _distance_matrix(residues_a, residues_b, ca_only):
    coordinates = []
    for residues in (residues_a, residues_b):
        chain_coordinates = []
        for residue in residues:
            atoms = [residue["CA"]] if ca_only else [atom for atom in residue.get_atoms() if atom.element != "H"]
            _require(atoms, "Residue has no selected coordinate atoms")
            chain_coordinates.append(np.asarray([atom.coord for atom in atoms], dtype=float))
        coordinates.append(chain_coordinates)
    result = np.full((len(residues_a), len(residues_b)), np.inf)
    for i, xyz_a in enumerate(coordinates[0]):
        for j, xyz_b in enumerate(coordinates[1]):
            squared = ((xyz_a[:, None, :] - xyz_b[None, :, :]) ** 2).sum(axis=-1)
            result[i, j] = np.sqrt(squared.min())
    _require(np.isfinite(result).all(), "Incomplete inter-chain distance matrix")
    return result


def _pae_summary(matrix, cutoff):
    return {
        "minimum_angstrom": _rounded(matrix.min()),
        "mean_angstrom": _rounded(matrix.mean()),
        "pairs_below_cutoff": int((matrix < cutoff).sum()),
        "pairs_at_or_below_cutoff": int((matrix <= cutoff).sum()),
    }


def _contact_summary(distances, pae_ab, pae_ba, plddt, distance_cutoff, pae_cutoff):
    mask = distances <= distance_cutoff
    result = {"distance_cutoff_angstrom": _rounded(distance_cutoff), "residue_pair_count": int(mask.sum())}
    if not mask.any():
        return result
    symmetric = (pae_ab + pae_ba.T) / 2
    values = symmetric[mask]
    indices_a, indices_b = np.where(mask)
    result.update({
        "minimum_symmetric_pae_angstrom": _rounded(values.min()),
        "median_symmetric_pae_angstrom": _rounded(np.median(values)),
        "mean_symmetric_pae_angstrom": _rounded(values.mean()),
        "maximum_symmetric_pae_angstrom": _rounded(values.max()),
        "symmetric_pairs_at_or_below_pae_cutoff": int((values <= pae_cutoff).sum()),
        "mean_plddt_chain_a": _rounded(plddt[indices_a].mean()),
        "mean_plddt_chain_b": _rounded(plddt[len(pae_ab) + indices_b].mean()),
    })
    return result


def _minimum_distance(distances, chains):
    index_a, index_b = np.unravel_index(np.argmin(distances), distances.shape)
    return {
        "distance_angstrom": _rounded(distances[index_a, index_b]),
        "chain_a_sequential_position": int(index_a + 1),
        "chain_a_author_residue_id": str(chains["A"][index_a].id[1]),
        "chain_b_sequential_position": int(index_b + 1),
        "chain_b_author_residue_id": str(chains["B"][index_b].id[1]),
    }


def _ipsae_rows(payload):
    lines = [line for line in payload.decode("ascii").splitlines() if line.strip()]
    header_index = next((i for i, line in enumerate(lines) if line.startswith("Chn1 Chn2")), None)
    _require(header_index is not None, "Missing ipSAE table header")
    header = lines[header_index].split()
    rows = []
    for line in lines[header_index + 1:]:
        values = line.split()
        _require(len(values) == len(header), "Malformed ipSAE table row")
        rows.append(dict(zip(header, values)))
    _require(rows, "Empty ipSAE table")
    return rows


def _iptm_d0chn(matrix, d0):
    per_aligned_residue = (1 / (1 + (matrix / d0) ** 2)).mean(axis=1)
    return float(per_aligned_residue.max())


def _verify_members(archive, inventory):
    expected = {item["name"]: item for item in inventory["files"]}
    _require(set(archive.namelist()) == set(expected), "Archive member inventory mismatch")
    for name, item in expected.items():
        path = Path(name)
        _require(not path.is_absolute() and ".." not in path.parts, "Unsafe archive member path")
        payload = archive.read(name)
        _require(len(payload) == item["bytes"], "Archive member size mismatch: " + name)
        _require(hashlib.sha256(payload).hexdigest() == item["sha256"], "Archive member digest mismatch: " + name)


def inspect_case(source, run_dir, prefix):
    live_path = Path(run_dir) / (prefix + "_live_record.json")
    live = source.load(live_path)
    _require(live["live_submitted"] is True, "Case is not a live model observation: " + prefix)
    _require(live["terminal_job"]["JobStatus"] == "Complete", "Case job is not complete: " + prefix)
    _require(live["cap_status"] == "within_cap", "Case cap was not respected: " + prefix)
    inventory = live["output_inventory"]
    archive_path = Path(inventory["archive_path"])
    source.register_file(archive_path, inventory["archive_sha256"])
    with ZipFile(source.root / archive_path) as archive:
        _verify_members(archive, inventory)
        fasta = _fasta(archive.read("input.fasta").decode("ascii"))
        chains, pdb_sequences = _pdb_chains(archive.read(MODEL_STEM + ".pdb"))
        scores = json.loads(archive.read(SCORES_NAME))
        ipsae_rows = _ipsae_rows(archive.read(MODEL_STEM + "_ipsae.txt"))
    _require(fasta == pdb_sequences, "FASTA/PDB sequence mismatch: " + prefix)
    settings = live["normalized_settings_redacted"]
    _require(settings["sequence"].split(":") == [fasta["A"], fasta["B"]], "Normalized sequence/FASTA mismatch: " + prefix)
    count_a, count_b = len(chains["A"]), len(chains["B"])
    pae = np.asarray(scores["pae"], dtype=float)
    plddt = np.asarray(scores["plddt"], dtype=float)
    _require(pae.shape == (count_a + count_b, count_a + count_b), "PAE matrix/chain-boundary mismatch: " + prefix)
    _require(plddt.shape == (count_a + count_b,), "pLDDT/chain-boundary mismatch: " + prefix)
    _require(np.isfinite(pae).all() and np.isfinite(plddt).all(), "Non-finite model confidence values: " + prefix)
    pae_ab, pae_ba = pae[:count_a, count_a:], pae[count_a:, :count_a]
    pae_cutoff = float(settings["pae_cutoff"])
    dist_cutoff = float(settings["dist_cutoff"])
    d0 = max(1.0, 1.24 * (max(count_a + count_b, 27.0) - 15.0) ** (1 / 3) - 1.8)
    calculated_iptm = {"A_B": _iptm_d0chn(pae_ab, d0), "B_A": _iptm_d0chn(pae_ba, d0)}
    asym_rows = {(row["Chn1"], row["Chn2"]): row for row in ipsae_rows if row["Type"] == "asym"}
    _require(set(asym_rows) == {("A", "B"), ("B", "A")}, "Missing asymmetric ipSAE rows: " + prefix)
    raw_iptm = {
        "A_B": float(asym_rows["A", "B"]["ipTM_d0chn"]),
        "B_A": float(asym_rows["B", "A"]["ipTM_d0chn"]),
    }
    iptm_errors = {key: abs(calculated_iptm[key] - raw_iptm[key]) for key in calculated_iptm}
    iptm_orientation_match = all(value <= 0.000001 for value in iptm_errors.values())
    cutoffs_match = all(
        float(row["PAE"]) == pae_cutoff and float(row["Dist"]) == dist_cutoff
        for row in ipsae_rows
    )
    reported_zero = all(
        float(row[name]) == 0
        for row in ipsae_rows
        for name in ("ipSAE", "ipSAE_d0chn", "ipSAE_d0dom")
    )
    no_low_pae = not (pae_ab < pae_cutoff).any() and not (pae_ba < pae_cutoff).any()
    raw_counts_zero = all(
        int(row[name]) == 0
        for row in ipsae_rows
        for name in ("nres1", "nres2", "dist1", "dist2")
    )
    zero_explained = reported_zero and no_low_pae and raw_counts_zero
    if not iptm_orientation_match or not cutoffs_match:
        status = "scoring_input_or_orientation_mismatch_requires_review"
    elif zero_explained:
        status = "zero_ipsae_explained_by_high_interchain_pae"
    elif reported_zero:
        status = "zero_ipsae_not_explained_by_pae_threshold"
    else:
        status = "nonzero_ipsae_observed"
    heavy_distances = _distance_matrix(chains["A"], chains["B"], ca_only=False)
    ca_distances = _distance_matrix(chains["A"], chains["B"], ca_only=True)
    return {
        "schema_version": 1,
        "case_id": prefix,
        "status": status,
        "evidence_status": "computed_provisional",
        "job_name": live["terminal_job"]["JobName"],
        "archive_path": archive_path.as_posix(),
        "archive_sha256": inventory["archive_sha256"],
        "normalized_request_digest": live["request_digest"],
        "archive_and_member_digests_verified": True,
        "fasta_pdb_normalized_sequences_exact": True,
        "pae_matrix_and_plddt_chain_boundaries_exact": True,
        "chain_residue_counts": {"A": count_a, "B": count_b},
        "model_protocol": {
            key: settings.get(key)
            for key in ("useMSA", "numSeeds", "numSamples", "seed", "numRecycles", "inputFormat")
        },
        "pae_cutoff_angstrom": _rounded(pae_cutoff),
        "interchain_pae": {
            "A_to_B": _pae_summary(pae_ab, pae_cutoff),
            "B_to_A": _pae_summary(pae_ba, pae_cutoff),
        },
        "physical_contacts": {
            "heavy_atom": _contact_summary(heavy_distances, pae_ab, pae_ba, plddt, dist_cutoff, pae_cutoff),
            "c_alpha": _contact_summary(ca_distances, pae_ab, pae_ba, plddt, dist_cutoff, pae_cutoff),
            "minimum_heavy_atom_pair": _minimum_distance(heavy_distances, chains),
        },
        "independent_iptm_orientation_check": {
            "d0_chain_angstrom": _rounded(d0),
            "calculated": {key: _rounded(value) for key, value in calculated_iptm.items()},
            "reported": raw_iptm,
            "absolute_errors": {key: _rounded(value) for key, value in iptm_errors.items()},
            "matches_to_1e-6": iptm_orientation_match,
        },
        "raw_ipsae_consistency": {
            "all_reported_ipsae_variants_zero": reported_zero,
            "all_reported_qualifying_residue_counts_zero": raw_counts_zero,
            "no_matrix_pairs_below_pae_cutoff": no_low_pae,
            "zero_explained_by_pae_threshold": zero_explained,
            "raw_cutoffs_match_request": cutoffs_match,
        },
    }


def run_confidence_review(root, run_dir, output_dir, previous_control_review):
    root = Path(root)
    run_dir = Path(run_dir)
    output_dir = Path(output_dir)
    source_run = (root / run_dir).resolve()
    if output_dir.resolve() == source_run or source_run in output_dir.resolve().parents:
        raise RealIntegrationError("Output directory must be outside the read-only source directory")
    source = SourceDocuments(root)
    previous = source.load(previous_control_review)
    previous_digest = source.digests[Path(previous_control_review).as_posix()]
    source_handoff_path = run_dir / "handoff.json"
    source_handoff = source.load(source_handoff_path)
    _require(source_handoff["checkpoint"]["active_jobs"] == [], "Source handoff still has active jobs")
    a5_analysis_path = run_dir / "a5_control_analysis.json"
    a5_analysis = source.load(a5_analysis_path)
    cases = {prefix: inspect_case(source, run_dir, prefix) for prefix in CASE_PREFIXES}
    a5 = cases["a5_control"]
    _require(a5["status"] == "zero_ipsae_explained_by_high_interchain_pae", "A5 discrepancy remains unresolved")
    source.assert_unchanged()
    review = {
        "schema_version": 1,
        "review_id": "stage2-a5-confidence-" + utc_now(),
        "created_utc": utc_now(),
        "status": "a5_zero_explained_by_high_pae_control_still_failed",
        "evidence_status": "computed_provisional",
        "supersedes": {
            "path": Path(previous_control_review).as_posix(),
            "sha256": previous_digest,
            "scope": "Resolves the immediate cause of zero ipSAE; preserves the failed-control and no-submission decisions.",
        },
        "cases": cases,
        "a5_discrepancy": {
            "immediate_cause": "No A5 inter-chain residue pair has PAE below the requested ipSAE cutoff.",
            "underlying_cause": "unresolved_model_uncertainty",
            "scoring_adapter_mismatch_detected": False,
            "sequence_chain_or_pae_alignment_mismatch_detected": False,
            "physical_pose_present_by_prior_provisional_rule": a5_analysis["physical_pose_present_by_provisional_50_percent_rule"],
            "prior_footprint_coverage_within_10_angstrom": a5_analysis["footprint_coverage_within_10_angstrom"],
            "prior_analysis_path": a5_analysis_path.as_posix(),
            "interpretation": "The predicted A5 coordinates contain substantial physical contact, but Chai assigns high error to the relative chain placement. Zero ipSAE follows from the model's PAE matrix and is not a contact-parser artifact. This neither proves nor disproves binding.",
        },
        "candidate_submission_recommended": False,
        "candidate_tiers_changed": False,
        "pipeline_usable_for_candidate_ranking": False,
        "new_provider_jobs_requested": False,
        "next_action": "Keep both candidates unpromoted. If another control is worth the spend, seek separate explicit approval for one MSA-enabled A5 control or a different predictor; the present review cannot predict that it will pass.",
        "caveat_ledger": {
            "actually_done": "Verified four downloaded Chai archives and every member digest; matched FASTA, PDB, normalized sequences, PAE dimensions, and pLDDT lengths; independently reproduced ipTM_d0chn orientation; recomputed inter-chain distances and PAE summaries.",
            "evidence_type": "Offline recomputation from real downloaded model outputs. These are computational predictions, not experimental observations.",
            "source_input_digests": "All source file and archive digests are recorded in source_digests; archive member digests were checked against each live record.",
            "unknowns": [
                "Why Chai produced high inter-chain PAE despite an A5-like physical footprint remains unknown.",
                "Expression, experimental binding, affinity, specificity, and viral neutralisation remain unknown.",
                "The candidates' zeros remain weak negative computational evidence, not clean experimental rejection.",
            ],
            "missing_checks": [
                "No MSA-enabled A5 control has been run.",
                "No alternative predictor, additional seed, or additional sample has been tested.",
                "No multi-model or experimental validation has been performed.",
            ],
            "interpretation_effect": "The review resolves the immediate scoring discrepancy but does not validate the prediction pipeline, rescue either candidate, or authorize more provider spend.",
        },
        "previous_decision_preserved": previous["candidate_submission_recommended"] is False,
        "source_digests": dict(sorted(source.digests.items())),
        "source_unchanged": True,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    review_path = output_dir / "confidence_review.json"
    write_json(review_path, review)
    handoff_path = output_dir / "handoff.json"
    handoff = {
        "schema_version": 1,
        "run_id": source_handoff["run_id"],
        "status": review["status"],
        "checkpoint": "a5_confidence_review_complete_control_failed_no_candidate_submission",
        "created_utc": review["created_utc"],
        "active_jobs": [],
        "all_stage2_jobs_terminal": source_handoff["checkpoint"]["all_stage2_jobs_terminal"],
        "candidate_submission_recommended": False,
        "candidate_ids": source_handoff["scientific_state"]["candidate_ids"],
        "pipeline_usable_for_candidate_ranking": False,
        "new_provider_jobs_requested": False,
        "no_resubmission_of_completed_jobs": True,
        "extends_source_handoff": {
            "path": source_handoff_path.as_posix(),
            "sha256": source.digests[source_handoff_path.as_posix()],
        },
        "confidence_review": {
            "path": str(review_path),
            "sha256": sha256_file(review_path),
            "immediate_cause": review["a5_discrepancy"]["immediate_cause"],
            "underlying_cause": review["a5_discrepancy"]["underlying_cause"],
        },
        "current_action": review["next_action"],
        "resume": {
            "entrypoints": [str(handoff_path), str(review_path), source_handoff_path.as_posix()],
            "candidate_submission": "Do not submit gc_mpnn_001 or gc_mpnn_002 from the current evidence.",
            "next_step": "Decide whether another control is worth a separately approved provider job; no new job is required by this offline review.",
        },
        "latest_pointer_updated": False,
        "source_handoff_unchanged": True,
        "source_unchanged": True,
    }
    write_json(handoff_path, handoff)
    source.assert_unchanged()
    summary = {
        "schema_version": 1,
        "status": review["status"],
        "created_utc": review["created_utc"],
        "review_path": str(review_path),
        "review_sha256": sha256_file(review_path),
        "handoff_path": str(handoff_path),
        "handoff_sha256": sha256_file(handoff_path),
        "candidate_submission_recommended": False,
        "pipeline_usable_for_candidate_ranking": False,
        "new_provider_jobs_requested": False,
        "original_control_review_unchanged": True,
        "source_unchanged": True,
    }
    write_json(output_dir / "summary.json", summary)
    return summary


def parser():
    result = argparse.ArgumentParser(prog="stage2.confidence_review", description="Independently diagnose downloaded Chai PAE and ipSAE outputs offline")
    result.add_argument("--root", default=".")
    result.add_argument("--run-dir", required=True)
    result.add_argument("--output-dir", required=True)
    result.add_argument("--previous-control-review", required=True)
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        summary = run_confidence_review(args.root, args.run_dir, args.output_dir, args.previous_control_review)
    except (RealIntegrationError, ValueError, TypeError, KeyError, OSError, BadZipFile) as error:
        print("stage2.confidence_review: " + str(error), file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
