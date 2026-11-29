import csv
import hashlib
import io

from stage1.util import atomic_write
from stage2.sequence import sequence_preflight


MAX_ROWS = 50


class SubmissionError(ValueError):
    pass


def _check_cap(cap):
    if isinstance(cap, bool) or not isinstance(cap, int) or not 1 <= cap <= MAX_ROWS:
        raise ValueError("Submission cap must be an integer from 1 to 50")


def _error(row, error_id, message):
    return {"row": row, "id": error_id, "message": message}


def validate_submission_rows(rows, cap=MAX_ROWS):
    _check_cap(cap)
    errors = []
    names = set()
    sequences = set()
    if len(rows) > cap:
        errors.append(_error(None, "too_many_rows", "Submission has %d rows; cap is %d." % (len(rows), cap)))
    for index, row in enumerate(rows, 1):
        if not isinstance(row, dict):
            errors.append(_error(index, "invalid_row", "Row must be an object with name and sequence."))
            continue
        name = row.get("name")
        sequence = row.get("sequence")
        if not isinstance(name, str) or not name.strip():
            errors.append(_error(index, "invalid_name", "Candidate name must be a nonempty string."))
        elif name != name.strip() or any(character in name for character in ",\r\n\t"):
            errors.append(_error(index, "unsafe_name", "Candidate name contains leading/trailing whitespace or CSV-delimiter/control characters."))
        elif name[0] in "=+-@":
            errors.append(_error(index, "unsafe_name", "Candidate name could be interpreted as a spreadsheet formula."))
        elif name in names:
            errors.append(_error(index, "duplicate_name", "Candidate name is duplicated: " + name))
        if isinstance(name, str):
            names.add(name)
        preflight = sequence_preflight(sequence, sequences)
        for flag in preflight["flags"]:
            if flag["severity"] == "hard_stop":
                errors.append(_error(index, flag["id"], flag["message"]))
        if isinstance(sequence, str) and sequence:
            sequences.add(sequence)
    return errors


def submission_csv(rows):
    errors = validate_submission_rows(rows)
    if errors:
        raise SubmissionError("Invalid submission rows: " + "; ".join(error["message"] for error in errors))
    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["name", "sequence"])
    for row in rows:
        writer.writerow([row["name"], row["sequence"]])
    return output.getvalue()


def write_submission_csv(path, rows):
    atomic_write(path, submission_csv(rows))


def build_submission(entries, cap=MAX_ROWS):
    _check_cap(cap)
    eligible = []
    excluded = []
    for entry in entries:
        candidate = entry["candidate"]
        evaluation = entry["evaluation"]
        candidate_id = candidate.get("candidate_id")
        if not evaluation.get("eligible") or not evaluation.get("submission_eligible"):
            excluded.append({
                "candidate_id": candidate_id,
                "reason": "policy_rejected",
                "hard_stops": evaluation.get("hard_stops", []),
            })
            continue
        if isinstance(evaluation.get("rank_group"), bool) or not isinstance(evaluation.get("rank_group"), int):
            raise SubmissionError("Eligible candidate has no integer rank group: " + str(candidate_id))
        eligible.append(entry)
    eligible.sort(key=lambda entry: (entry["evaluation"]["rank_group"], entry["candidate"].get("candidate_id") or ""))
    overflow = eligible[cap:]
    eligible = eligible[:cap]
    for entry in overflow:
        excluded.append({"candidate_id": entry["candidate"].get("candidate_id"), "reason": "outside_submission_cap"})
    rows = [
        {"name": entry["candidate"]["candidate_id"], "sequence": entry["candidate"]["sequence"]}
        for entry in eligible
    ]
    errors = validate_submission_rows(rows, cap)
    if not eligible:
        errors.append(_error(None, "no_eligible_candidates", "No eligible candidates are available; refusing to create an empty submission."))
    included = [{
        "candidate_id": entry["candidate"]["candidate_id"],
        "tier": entry["evaluation"]["tier"],
        "rank_group": entry["evaluation"]["rank_group"],
        "sequence_sha256": hashlib.sha256(entry["candidate"]["sequence"].encode("ascii")).hexdigest(),
    } for entry in eligible]
    return {
        "valid": not errors,
        "cap": cap,
        "ordering": "rank_group_then_candidate_id",
        "ordering_caveat": "This is deterministic evidence-tier ordering, not a measured-affinity ranking.",
        "rows": rows,
        "included": included,
        "excluded": excluded,
        "errors": errors,
    }
