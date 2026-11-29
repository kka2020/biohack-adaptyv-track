from collections import Counter


ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")
HYDROPHOBIC = frozenset("AVILMFWY")
MAX_LENGTH = 250
HOMOPOLYMER_LIMIT = 5
LOW_COMPLEXITY_DISTINCT_LIMIT = 6
LOW_COMPLEXITY_FRACTION = 0.5
HYDROPHOBIC_RUN_LIMIT = 5


def _maximum_run(sequence, residues=None):
    maximum = current = 0
    previous = None
    for residue in sequence:
        if residues is None:
            current = current + 1 if residue == previous else 1
        else:
            current = current + 1 if residue in residues else 0
        maximum = max(maximum, current)
        previous = residue
    return maximum


def sequence_preflight(sequence, existing_sequences=()):
    flags = []
    valid = isinstance(sequence, str) and bool(sequence)
    if not isinstance(sequence, str):
        flags.append({"id": "non_string_sequence", "severity": "hard_stop", "message": "Sequence must be a string."})
        sequence = ""
    if not sequence:
        valid = False
        flags.append({"id": "empty_sequence", "severity": "hard_stop", "message": "Sequence is empty."})
    invalid = sorted(set(sequence) - ALPHABET)
    if invalid:
        valid = False
        flags.append({
            "id": "nonstandard_residues",
            "severity": "hard_stop",
            "message": "Sequence contains nonstandard or multichain characters: " + " ".join(invalid),
        })
    if len(sequence) > MAX_LENGTH:
        valid = False
        flags.append({
            "id": "sequence_too_long",
            "severity": "hard_stop",
            "message": "Sequence length %d exceeds the %d-residue cap." % (len(sequence), MAX_LENGTH),
        })
    duplicate = bool(sequence) and sequence in set(existing_sequences)
    if duplicate:
        flags.append({
            "id": "duplicate_sequence",
            "severity": "hard_stop",
            "message": "Sequence duplicates another candidate and cannot be exported twice.",
        })

    counts = Counter(sequence)
    length = len(sequence)
    maximum_fraction = max(counts.values(), default=0) / length if length else 0.0
    homopolymer = _maximum_run(sequence)
    hydrophobic_run = _maximum_run(sequence, HYDROPHOBIC)
    if homopolymer >= HOMOPOLYMER_LIMIT:
        flags.append({
            "id": "homopolymer",
            "severity": "advisory",
            "message": "Longest identical-residue run is %d; this is a complexity caveat, not automatic rejection." % homopolymer,
        })
    if length and (len(counts) < LOW_COMPLEXITY_DISTINCT_LIMIT or maximum_fraction >= LOW_COMPLEXITY_FRACTION):
        flags.append({
            "id": "low_complexity",
            "severity": "advisory",
            "message": "Sequence has low residue diversity; this heuristic does not prove poor folding or binding.",
        })
    if hydrophobic_run >= HYDROPHOBIC_RUN_LIMIT:
        flags.append({
            "id": "hydrophobic_run",
            "severity": "advisory",
            "message": "A long hydrophobic-residue run may warrant structural review; sequence alone cannot show exposure or aggregation.",
        })

    metrics = {
        "sequence_length": length,
        "sequence_cysteine_count": counts.get("C", 0),
        "sequence_net_charge": counts.get("K", 0) + counts.get("R", 0) - counts.get("D", 0) - counts.get("E", 0),
        "sequence_hydrophobic_fraction": round(sum(counts.get(residue, 0) for residue in HYDROPHOBIC) / length, 6) if length else 0.0,
        "sequence_max_homopolymer": homopolymer,
        "sequence_max_hydrophobic_run": hydrophobic_run,
        "sequence_distinct_residues": len(counts),
        "sequence_max_residue_fraction": round(maximum_fraction, 6),
    }
    caveats = [flag["message"] for flag in flags if flag["severity"] == "advisory"]
    caveats.append("Sequence-only charge, complexity, and hydrophobic heuristics do not establish expression, exposure, aggregation, folding, or binding.")
    caveats.append("Sequence-only checks cannot distinguish intended residues from an in-alphabet purification tag; tag removal must be verified from provenance.")
    return {
        "valid": valid,
        "duplicate": duplicate,
        "submission_eligible": valid and not duplicate,
        "state": "completed" if valid else "failed",
        "evidence_status": "computed_provisional",
        "metrics": metrics,
        "flags": flags,
        "caveats": caveats,
        "thresholds": {
            "maximum_length": MAX_LENGTH,
            "homopolymer_run": HOMOPOLYMER_LIMIT,
            "low_complexity_distinct_residues": LOW_COMPLEXITY_DISTINCT_LIMIT,
            "low_complexity_max_residue_fraction": LOW_COMPLEXITY_FRACTION,
            "hydrophobic_run": HYDROPHOBIC_RUN_LIMIT,
        },
    }
