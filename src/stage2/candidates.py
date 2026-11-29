import copy


def build_candidate_record(
    *,
    candidate_id,
    sequence,
    policy,
    provenance,
    provider,
    work_completed,
    evidence_status,
    target_coordinates_verified,
    evaluations=None,
    metrics=None,
    unknowns=None,
    caveats=None,
):
    target = copy.deepcopy(policy["scope"]["target"])
    target["hotspots_present_with_observed_coordinates"] = target_coordinates_verified
    return {
        "schema_version": 1,
        "candidate_id": candidate_id,
        "evidence_status": evidence_status,
        "sequence": sequence,
        "target": target,
        "provenance": copy.deepcopy(provenance),
        "provider": copy.deepcopy(provider),
        "work_completed": work_completed,
        "evaluations": copy.deepcopy(evaluations) if evaluations is not None else {},
        "metrics": copy.deepcopy(metrics) if metrics is not None else {},
        "unknowns": copy.deepcopy(unknowns) if unknowns is not None else [],
        "caveats": copy.deepcopy(caveats) if caveats is not None else [],
    }


def attach_sequence_preflight(record, preflight):
    if not isinstance(record, dict):
        raise ValueError("candidate record must be an object")
    for field in ("evaluations", "metrics"):
        if not isinstance(record.get(field), dict):
            raise ValueError(field + " must be an object")
    if not isinstance(record.get("caveats"), list) or not all(isinstance(item, str) and item for item in record["caveats"]):
        raise ValueError("caveats must be a list of nonempty strings")
    if "developability" in record["evaluations"]:
        raise ValueError("Refusing to overwrite an existing developability evaluation")
    result = copy.deepcopy(record)
    result["evaluations"]["developability"] = {
        "evidence_status": preflight["evidence_status"],
        "state": preflight["state"],
        "flags": copy.deepcopy(preflight["flags"]),
        "thresholds": copy.deepcopy(preflight["thresholds"]),
    }
    result["metrics"].update(copy.deepcopy(preflight["metrics"]))
    result["caveats"].extend(preflight["caveats"])
    return result
