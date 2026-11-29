from pathlib import Path

from stage2.candidates import build_candidate_record
from stage2.evaluation_policy import load_policy


ROOT = Path(__file__).resolve().parents[1]
POLICY_PATH = ROOT / "config" / "stage2_evaluation_policy_hackathon_v2.json"
POLICY = load_policy(POLICY_PATH)
FIXTURE_SEQUENCE = "ACDEFGHIKLMNPQRSTVWY" * 3 + "ACDEFGHIKL"


def candidate_record(candidate_id="fixture-candidate", sequence=FIXTURE_SEQUENCE, **changes):
    record = build_candidate_record(
        candidate_id=candidate_id,
        sequence=sequence,
        policy=POLICY,
        provenance={
            "run_id": "fixture-only-run",
            "source_path": "tests/fixtures/stage2-policy-only",
            "input_sha256": "1" * 64,
            "output_sha256": "2" * 64,
        },
        provider={
            "used": True,
            "job_authorized": True,
            "within_spend_cap": True,
            "job_name": "fixture-only-job",
        },
        work_completed="Synthetic fixture for offline tooling tests; not a real Gc candidate or binding result.",
        evidence_status="real_observed",
        target_coordinates_verified=True,
        unknowns=["Experimental binding is unknown."],
        caveats=["Fixture data is not a scientific result."],
    )
    record.update(changes)
    return record


def evaluated_entry(candidate_id, rank_group, sequence=FIXTURE_SEQUENCE):
    candidate = candidate_record(candidate_id, sequence)
    tier = {0: "A_evaluated", 1: "B_partially_evaluated", 2: "C_generated_unscreened"}[rank_group]
    return {
        "candidate": candidate,
        "evaluation": {
            "eligible": True,
            "submission_eligible": True,
            "tier": tier,
            "rank_group": rank_group,
            "hard_stops": [],
        },
    }
