import copy
import math
import re


DIGEST = re.compile(r"^[0-9a-f]{64}$")


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _digest(value):
    return isinstance(value, str) and DIGEST.fullmatch(value) is not None


def _number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _strings(value, field):
    if not isinstance(value, list) or not all(_text(item) for item in value):
        raise ValueError(field + " must be a list of nonempty strings")
    return list(value)


def _gate_number(metrics, name, gate, limit, missing, weak, comparison):
    value = metrics.get(name)
    if not _number(value):
        missing.add(gate)
        return None
    if not comparison(value, limit):
        weak.add(gate)
    return value


def _evaluate_gates(candidate, policy, missing, weak):
    metrics = candidate.get("metrics", {})
    if not isinstance(metrics, dict):
        raise ValueError("metrics must be an object")
    gates = policy["pilot_shortlist_gates"]
    filters = metrics.get("design_filters_pass")
    if filters is None:
        missing.add("design_filters")
    elif filters is not True:
        weak.add("design_filters")
    _gate_number(metrics, "design_ptm", "design_ptm", gates["design_ptm_minimum"], missing, weak, lambda value, limit: value >= limit)
    _gate_number(metrics, "filter_rmsd_angstrom", "filter_rmsd", gates["filter_rmsd_maximum_angstrom"], missing, weak, lambda value, limit: value <= limit)

    hotspot_metrics = metrics.get("hotspots")
    if not isinstance(hotspot_metrics, list):
        missing.add("epitope_geometry")
        hotspot_metrics = []
    by_position = {}
    for item in hotspot_metrics:
        if not isinstance(item, dict) or not isinstance(item.get("position"), int):
            raise ValueError("Each hotspot metric must include an integer position")
        position = item["position"]
        if position in by_position:
            raise ValueError("Duplicate hotspot metric position: " + str(position))
        by_position[position] = item
    direct_contacts = 0
    for position in candidate["target"]["hotspots"]:
        item = by_position.get(position)
        if item is None:
            missing.add("epitope_geometry:" + str(position))
            continue
        distance = item.get("nearest_distance_angstrom")
        if not _number(distance):
            missing.add("epitope_geometry:" + str(position))
            continue
        if distance < 0:
            raise ValueError("Hotspot distance must be non-negative")
        if distance > gates["epitope_geometry"]["every_selected_hotspot_maximum_nearest_distance_angstrom"]:
            weak.add("epitope_geometry:" + str(position))
        if distance <= gates["epitope_geometry"]["direct_contact_distance_angstrom"] and not item.get("is_purification_or_cloning_tag", False):
            direct_contacts += 1
    if direct_contacts < gates["epitope_geometry"]["minimum_hotspots_with_direct_contact_angstrom"]:
        weak.add("direct_hotspot_contacts")

    _gate_number(metrics, "target_core_ca_rmsd_angstrom", "target_drift", gates["target_drift"]["shared_observed_core_ca_rmsd_maximum_angstrom"], missing, weak, lambda value, limit: value <= limit)
    binder_fold = metrics.get("binder_fold")
    if not isinstance(binder_fold, dict):
        missing.add("binder_fold")
    else:
        _gate_number(binder_fold, "filter_rmsd_angstrom", "binder_fold", gates["binder_fold"]["boltzgen_filter_rmsd_maximum_angstrom"], missing, weak, lambda value, limit: value <= limit)
    developability = metrics.get("developability")
    if not isinstance(developability, dict):
        missing.add("developability")
    else:
        protocol_pass = developability.get("protocol_liability_filters_pass")
        if protocol_pass is not None and protocol_pass is not True:
            weak.add("developability")
        for name in ("liability_high_severity_violations", "liability_num_violations"):
            value = developability.get(name)
            if value is None:
                continue
            if not _number(value) or value < 0:
                raise ValueError(name + " must be a non-negative finite number or null")
            if value > 0:
                weak.add("developability_liabilities")

    interface = metrics.get("independent_interface")
    if not isinstance(interface, dict):
        missing.add("independent_interface")
    else:
        independent = policy["submission_recommendation_gates"]["independent_interface"]
        _gate_number(interface, "ipSAE_interface", "independent_ipSAE", independent["ipSAE_interface_minimum"], missing, weak, lambda value, limit: value >= limit)
        pairs = interface.get("intended_hotspot_pairs_with_symmetric_pae_at_most_10_angstrom")
        if not _number(pairs):
            missing.add("intended_hotspot_pae_pairs")
        elif pairs < independent["minimum_intended_hotspot_pairs_with_symmetric_pae_at_most_10_angstrom"]:
            weak.add("intended_hotspot_pae_pairs")
        rechecked = interface.get("intended_epitope_geometry_rechecked")
        if rechecked is None:
            missing.add("independent_epitope_recheck")
        elif rechecked is not True:
            weak.add("independent_epitope_recheck")

    confirmation = metrics.get("confirmation")
    if not isinstance(confirmation, dict):
        missing.add("confirmation")
    else:
        second = confirmation.get("second_model_or_second_seed")
        if second is None:
            missing.add("second_model_or_second_seed")
        elif second is not True:
            weak.add("second_model_or_second_seed")
        reproduced = confirmation.get("intended_epitope_reproduced")
        if reproduced is None:
            missing.add("confirmation_epitope_reproduced")
        elif reproduced is not True:
            weak.add("confirmation_epitope_reproduced")
        no_clash = confirmation.get("no_severe_clash")
        if no_clash is None:
            missing.add("confirmation_no_severe_clash")
        elif no_clash is not True:
            weak.add("confirmation_no_severe_clash")
    return direct_contacts


def _hard_stops(candidate, policy):
    stops = set()
    if candidate["evidence_status"] not in policy["record_contract"]["supporting_evidence_statuses"]:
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
    if not _text(candidate.get("work_completed")):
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
    if not isinstance(target, dict):
        target = {}
        stops.add("wrong_target_identity")
    site = policy["scope"]["sites"].get(target.get("site_id"))
    if (
        target.get("sha256") != policy["scope"]["target_sha256"]
        or target.get("chain") != policy["scope"]["target_chain"]
        or site is None
        or target.get("hotspots") != (site or {}).get("hotspots")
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
    metrics = candidate.get("metrics", {})
    clashes = metrics.get("binder_target_pairs_below_2_angstrom") if isinstance(metrics, dict) else None
    if clashes is None:
        pass
    elif not _number(clashes):
        raise ValueError("binder_target_pairs_below_2_angstrom must be a finite number or null")
    elif clashes < 0:
        raise ValueError("binder_target_pairs_below_2_angstrom must be non-negative")
    elif clashes > 0:
        stops.add("severe_clash")
    return stops


def _ledger(candidate, policy, missing, weak):
    unknowns = _strings(candidate.get("unknowns", []), "unknowns")
    unknowns.append("Experimental binding, affinity, specificity, expression, and viral neutralisation remain unobserved.")
    limitations = _strings(candidate.get("caveats", []), "caveats")
    limitations.extend(policy["caveat_ledger"]["persistent_limitations"])
    if missing:
        limitations.append("Required metrics are missing and cannot pass their gates: " + ", ".join(missing) + ".")
    if weak:
        limitations.append("One or more scientific checks are weak and do not support submission readiness: " + ", ".join(weak) + ".")
    limitations.append("This classification does not itself authorize export or a new provider job.")
    return {
        "what_was_done": candidate["work_completed"],
        "evidence_type": candidate["evidence_status"],
        "source_input_digest": candidate["provenance"]["input_sha256"],
        "source_output_digest": candidate["provenance"]["output_sha256"],
        "unknowns": unknowns,
        "missing_checks": sorted(missing),
        "failed_checks": _strings(candidate.get("failed_checks", []), "failed_checks"),
        "weak_checks": sorted(weak),
        "interpretation_limitations": limitations,
    }


def evaluate_candidate(candidate, policy):
    if not isinstance(candidate, dict):
        raise ValueError("candidate must be an object")
    if not _text(candidate.get("candidate_id")):
        raise ValueError("candidate_id must be a nonempty string")
    if not _text(candidate.get("evidence_status")):
        raise ValueError("evidence_status must be a nonempty string")
    stops = _hard_stops(candidate, policy)
    if stops:
        return {
            "candidate_id": candidate["candidate_id"],
            "tier": "rejected",
            "rank_group": None,
            "eligible": False,
            "submission_recommended": False,
            "export_authorized": False,
            "hard_stops": sorted(stops),
        }
    missing = set()
    weak = set()
    direct_contacts = _evaluate_gates(candidate, policy, missing, weak)
    if missing:
        tier = "hold_for_evidence"
    elif weak:
        tier = "unvalidated_fallback"
    else:
        tier = "submission_recommended"
    return {
        "candidate_id": candidate["candidate_id"],
        "tier": tier,
        "rank_group": policy["tiers"][tier]["rank_group"],
        "eligible": True,
        "submission_recommended": tier == "submission_recommended",
        "export_authorized": False,
        "hard_stops": [],
        "missing_metrics": sorted(missing),
        "weak_checks": sorted(weak),
        "intended_hotspot_direct_contacts": direct_contacts,
        "metrics": copy.deepcopy(candidate.get("metrics", {})),
        "caveat_ledger": _ledger(candidate, policy, missing, weak),
    }


def evaluate_candidates(candidates, policy):
    results = []
    seen_ids = set()
    seen_sequences = set()
    for candidate in candidates:
        result = evaluate_candidate(candidate, policy)
        duplicate = candidate["candidate_id"] in seen_ids or (
            isinstance(candidate["sequence"], str) and candidate["sequence"] in seen_sequences
        )
        if duplicate:
            result.update({
                "tier": "rejected",
                "rank_group": None,
                "eligible": False,
                "submission_recommended": False,
                "export_authorized": False,
                "hard_stops": sorted(set(result["hard_stops"]) | {"duplicate_candidate" if candidate["candidate_id"] in seen_ids else "duplicate_sequence"}),
            })
            result.pop("caveat_ledger", None)
        seen_ids.add(candidate["candidate_id"])
        if isinstance(candidate["sequence"], str):
            seen_sequences.add(candidate["sequence"])
        results.append(result)
    return results


def _nullable(value, descending):
    if value is None:
        return math.inf
    return -value if descending else value


def rank_evaluations(results, policy):
    def key(result):
        metrics = result.get("metrics", {})
        interface = metrics.get("independent_interface", {}) if isinstance(metrics, dict) else {}
        return (
            result["rank_group"] if result["rank_group"] is not None else 99,
            -result.get("intended_hotspot_direct_contacts", 0),
            _nullable(interface.get("ipSAE_interface"), True),
            _nullable(metrics.get("filter_rmsd_angstrom"), False),
            _nullable(metrics.get("design_ptm"), True),
            _nullable(metrics.get("liability_score"), False),
            result["candidate_id"],
        )
    return sorted(results, key=key)


def select_for_export(results, policy):
    selected = []
    excluded = []
    backbone_counts = {}
    for result in rank_evaluations(results, policy):
        if result["tier"] != "submission_recommended":
            excluded.append({"candidate_id": result["candidate_id"], "reason": "not_submission_recommended"})
            continue
        group = result["metrics"].get("backbone_group", result["candidate_id"])
        if backbone_counts.get(group, 0) >= policy["ranking"]["maximum_sequences_per_backbone_group"]:
            excluded.append({"candidate_id": result["candidate_id"], "reason": "backbone_group_cap"})
            continue
        if len(selected) >= policy["ranking"]["submission_cap"]:
            excluded.append({"candidate_id": result["candidate_id"], "reason": "submission_cap"})
            continue
        backbone_counts[group] = backbone_counts.get(group, 0) + 1
        selected.append(result)
    return {
        "export_authorized": False,
        "explicit_export_decision_required": True,
        "candidates": selected,
        "excluded": excluded,
        "submission_cap": policy["ranking"]["submission_cap"],
        "maximum_sequences_per_backbone_group": policy["ranking"]["maximum_sequences_per_backbone_group"],
    }
