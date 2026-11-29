def build_control_matrix(a5_draft, decoy_draft, monomer_draft, created_utc):
    return {
        "schema_version": 1,
        "matrix_id": "stage2-control-interpretation-2026-11-29",
        "created_utc": created_utc,
        "predeclared_before_control_result_review": True,
        "control_results_read": False,
        "source_candidate_status": "no_candidates_promoted",
        "controls": {
            "A5_control": {
                "job_name": a5_draft["job_name"],
                "status": "unresolved",
                "purpose": "Test whether the same prediction and scoring pipeline recovers a known A5 interface without supplying its known pose as a template.",
                "outcomes": [
                    {
                        "observation": "A confident intended A5 interface is recovered",
                        "interpretation": "The pipeline can recover a known binder, making weak candidate interfaces more meaningful.",
                        "candidate_action": "Retain candidate evidence with its caveats; do not promote automatically.",
                    },
                    {
                        "observation": "A5 also has ipSAE zero or no intended interface",
                        "interpretation": "The scoring or prediction pipeline may be miscalibrated for this system, so candidate zeros cannot be treated as clean scientific rejection.",
                        "candidate_action": "Investigate the instrument before interpreting candidate negatives or positives.",
                    },
                ],
            },
            "reversed_sequence_decoy": {
                "job_name": decoy_draft["job_name"],
                "status": "unresolved",
                "source_candidate": decoy_draft["source_candidate"],
                "purpose": "Check for obviously nonspecific interface scores using a computational decoy, not an experimentally verified negative.",
                "outcomes": [
                    {
                        "observation": "The decoy receives a strong intended-interface score",
                        "interpretation": "The pipeline may reward nonspecific or implausible interfaces.",
                        "candidate_action": "Investigate before trusting any positive candidate result.",
                    },
                    {
                        "observation": "The decoy receives a weak interface score",
                        "interpretation": "This is consistent with useful pipeline behavior but does not prove specificity.",
                        "candidate_action": "Retain the control caveat and evaluate candidates on their own evidence.",
                    },
                ],
            },
            "binder_alone": {
                "job_name": monomer_draft["job_name"],
                "status": "unresolved",
                "candidate_id": monomer_draft["candidate_id"],
                "purpose": "Check whether the designed binder is predicted to retain a coherent fold without Gc; this does not test binding.",
                "outcomes": [
                    {
                        "observation": "Binder-alone structure is self-consistent with the designed backbone",
                        "interpretation": "Sequence foldability is supported computationally, while target binding remains unproven.",
                        "candidate_action": "Record foldability separately from interface evidence.",
                    },
                    {
                        "observation": "Binder-alone structure is inconsistent with the designed backbone",
                        "interpretation": "A sequence or folding problem may explain the weak complex interface.",
                        "candidate_action": "Record the folding caveat; do not describe the candidate as a validated binder.",
                    },
                ],
            },
        },
        "rules": [
            "One seed and one sample are not independent experimental validation.",
            "A computational decoy is not an experimentally verified negative control.",
            "Control outcomes inform interpretation but do not automatically promote or reject a candidate.",
            "Preserve the source no_candidates_promoted decision until a separately documented review.",
            "Prediction confidence is not measured affinity or proof of binding or viral neutralisation.",
        ],
    }
