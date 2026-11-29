import copy
import json
import re
from pathlib import Path


DIGEST = re.compile(r"^[0-9a-f]{64}$")


def load_policy(path):
    with Path(path).open(encoding="utf-8") as handle:
        return json.load(handle)


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _digest(value):
    return isinstance(value, str) and DIGEST.fullmatch(value) is not None


def _supporting(record, policy):
    return (
        isinstance(record, dict)
        and record.get("evidence_status") in policy["supporting_evidence_statuses"]
        and record.get("state") in policy["supporting_states"]
    )


def _evaluations(candidate):
    evaluations = candidate.get("evaluations", {})
    if not isinstance(evaluations, dict):
        raise ValueError("evaluations must be an object")
    return evaluations


def _string_list(candidate, field):
    value = candidate.get(field, [])
    if not isinstance(value, list) or not all(_text(item) for item in value):
        raise ValueError(field + " must be a list of nonempty strings")
    return list(value)


def _check_names(candidate, policy, states):
    evaluations = _evaluations(candidate)
    names = []
    for name in policy["evaluation_checks"]:
        record = evaluations.get(name)
        if not isinstance(record, dict):
            if "missing" in states:
                names.append(name)
        elif record.get("state") in states:
            names.append(name)
        elif record.get("state") not in {"completed", "weak", "failed"} and "missing" in states:
            names.append(name)
    return names


def _caveat_ledger(candidate, policy, tier):
    evaluations = _evaluations(candidate)
    missing = _check_names(candidate, policy, {"missing"})
    failed = _check_names(candidate, policy, {"failed"})
    weak = _check_names(candidate, policy, {"weak"})
    unknowns = _string_list(candidate, "unknowns")
    unrecognized = [
        name for name, record in evaluations.items()
        if isinstance(record, dict) and record.get("state") not in {"completed", "weak", "failed", "missing"}
    ]
    if unrecognized:
        unknowns.append("Checks with missing or unrecognized states: " + ", ".join(sorted(unrecognized)) + ".")
    unknowns.append("Experimental binding, affinity, and viral neutralisation remain unobserved.")
    limitations = _string_list(candidate, "caveats")
    limitations.append("Model confidence and structural scores are not measured affinity or proof of binding.")
    if tier == "B_partially_evaluated":
        limitations.append("Evaluation is incomplete; this candidate normally ranks below candidates with more complete evidence.")
    if tier == "C_generated_unscreened":
        limitations.append("This is an unscreened fallback; no predicted binding mode has been established.")
    if weak:
        limitations.append("Weak check outcomes are retained as limitations rather than converted into passes.")
    if failed:
        limitations.append("Failed checks are preserved as failed or incomplete evidence, not successful screens.")
    non_supporting_labels = sorted({
        str(record.get("evidence_status"))
        for record in evaluations.values()
        if isinstance(record, dict)
        and record.get("evidence_status") not in policy["supporting_evidence_statuses"]
    })
    if non_supporting_labels:
        limitations.append("Non-supporting or unresolved checks were not counted as validation: " + ", ".join(non_supporting_labels) + ".")
    provenance = candidate["provenance"]
    return {
        "what_was_done": candidate["work_completed"],
        "evidence_type": candidate["evidence_status"],
        "source_input_digest": provenance["input_sha256"],
        "source_output_digest": provenance["output_sha256"],
        "unknowns": unknowns,
        "missing_checks": missing,
        "failed_checks": failed,
        "weak_checks": weak,
        "interpretation_limitations": limitations,
    }


def evaluate_candidate(candidate, policy):
    if not isinstance(candidate, dict):
        raise ValueError("candidate must be an object")
    evaluations = _evaluations(candidate)
    if not isinstance(candidate.get("metrics", {}), dict):
        raise ValueError("metrics must be an object")
    _string_list(candidate, "unknowns")
    _string_list(candidate, "caveats")
    stops = set()
    candidate_id = candidate.get("candidate_id")
    evidence_status = candidate.get("evidence_status")
    if not _text(candidate_id) or not _text(candidate.get("work_completed")):
        stops.add("untraceable_provenance")
    if evidence_status not in policy["supporting_evidence_statuses"]:
        stops.add("non_real_candidate_evidence")

    provenance = candidate.get("provenance")
    if not isinstance(provenance, dict):
        provenance = {}
        stops.add("untraceable_provenance")
    for field in policy["record_contract"]["required_provenance_fields"]:
        value = provenance.get(field)
        if field.endswith("_sha256"):
            if not _digest(value):
                stops.add("untraceable_provenance")
        elif not _text(value):
            stops.add("untraceable_provenance")

    sequence = candidate.get("sequence")
    contract = policy["record_contract"]["sequence"]
    if (
        not isinstance(sequence, str)
        or not sequence
        or len(sequence) > contract["maximum_length"]
        or any(residue not in contract["alphabet"] for residue in sequence)
    ):
        stops.add("ineligible_sequence")

    target = candidate.get("target")
    expected = policy["scope"]["target"]
    if not isinstance(target, dict):
        target = {}
        stops.add("wrong_target_identity")
    if (
        target.get("sha256") != expected["sha256"]
        or target.get("chain") != expected["chain"]
        or target.get("hotspots") != expected["hotspots"]
    ):
        stops.add("wrong_target_identity")
    if target.get("hotspots_present_with_observed_coordinates") is not True:
        stops.add("hotspots_missing_coordinates")

    provider = candidate.get("provider")
    if not isinstance(provider, dict) or not isinstance(provider.get("used"), bool):
        stops.add("untraceable_provenance")
        provider = {}
    if provider.get("used") and (
        provider.get("job_authorized") is not True
        or provider.get("within_spend_cap") is not True
        or not _text(provider.get("job_name"))
    ):
        stops.add("unapproved_provider_spend")

    if stops:
        return {
            "candidate_id": candidate_id,
            "eligible": False,
            "submission_eligible": False,
            "tier": "rejected",
            "rank_group": None,
            "hard_stops": sorted(stops),
        }

    screens = {
        name
        for name, check in policy["evaluation_checks"].items()
        if check["candidate_screen"] and _supporting(evaluations.get(name), policy)
    }
    required = {
        name for name, check in policy["evaluation_checks"].items()
        if check["candidate_screen"] and check.get("required_for_tier_a") is True
    }
    if required and required.issubset(screens) and len(screens) >= max(2, len(required)):
        tier = "A_evaluated"
    elif screens:
        tier = "B_partially_evaluated"
    else:
        tier = "C_generated_unscreened"
    return {
        "candidate_id": candidate_id,
        "eligible": True,
        "submission_eligible": True,
        "tier": tier,
        "rank_group": policy["tiers"][tier]["rank_group"],
        "hard_stops": [],
        "metrics": copy.deepcopy(candidate.get("metrics", {})),
        "caveat_ledger": _caveat_ledger(candidate, policy, tier),
    }
