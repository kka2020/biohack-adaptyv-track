You are a fresh, independent Stage 1 site reviewer. Work in /Users/kavin/projects/biohack-adaptyv.

Read ROADMAP.md lines 56-65, .devin/orchestration/stage1/workstreams.json, config/site_decision_policy.json and the root-specified real-data artifacts. Do not use STAGE1_PLAN.md to narrow requirements. You did not implement the metrics and must not change the frozen policy or any source file.

Your only permitted write is artifacts/stage1/orchestration/site_decision_review.json. Do not create or edit a generation target, provider files or shared reports.

Apply the frozen policy to a5_contacts.json, patch_metrics.json, patch_comparison.tsv, the existing target audit/residue map and site evidence. Verify policy and source digests before deciding. Produce schema_version 1 JSON with policy/metrics/source digests, UTC review timestamp, reviewer provenance, per-site suitable/unsuitable/unresolved outcomes, ordered/exposure/geometry/coherence/glycan/domain-chain evidence, conformation-dependent risks, primary and secondary decisions, and 3-6 eligible hotspots only if justified.

Every hotspot must include PDB ID, entity ID, archive chain and sequence IDs, author chain/residue IDs, insertion code, Gc and UniProt positions, expected/deposited residue, exposure/occlusion evidence and coordinate status. 3D8 may be primary only if it passes the frozen checks. A5/3G1 secondary status must state disorder risk. Trimer-specific 5LJZ occlusion is conformation-dependent risk, not automatic rejection. If both sites are unresolved, set canary_only true and do not invent hotspots.

Distinguish published A5 observations from newly computed contacts and 3D8 peptide evidence from an observed antibody contact map. This is a computational structural review, not experimental binding evidence. Return DONE with the JSON path, decision summary and unresolved questions. If the policy cannot be applied objectively or artifacts are inconsistent, write no decision and return NEEDS_ADVISOR with evidence.

For this run use only these real artifacts:
- config/site_decision_policy.json (SHA-256 73a1959d459861817fc084bd1ad2ed3e866c9491cc572285d7bf8c1172b239ca)
- artifacts/stage1/audit-e293c149206e3e48/structure_release/a5_contacts.json
- artifacts/stage1/audit-e293c149206e3e48/structure_release/patch_metrics.json
- artifacts/stage1/audit-e293c149206e3e48/structure_release/patch_comparison.tsv
- artifacts/stage1/audit-e293c149206e3e48/evaluation_final/evaluation_target.json and target_5LJY_gc.pdb (target SHA-256 fa02036018aab98515dccf313ce8476b2092621b999e6d0bc7fcbfdab0ab40e6)
- artifacts/stage1/audit-e293c149206e3e48/target_audit.json, residue_map.tsv and site_evidence.json

The decision JSON must include policy_id and policy {path,sha256}, patch_metrics {path,sha256}, evaluation_target {path,sha256}, source_digests for 5LJY, provenance.a5_contacts {path,sha256}, reviewed_at UTC and reviewer provenance. Use site_outcomes with exactly 3D8 and A5_3G1. Include a decision object with primary, secondary, the exact run_scope from the matching frozen-matrix row, canary_only and hotspots. Hotspots may also be nested per site, but every suitable site requires its own reviewed 3-6 set. Every hotspot must carry all identity fields required by src/stage1/target.py, including model/entity/archive/author IDs, residue_name, expected_residue, deposited_residue, evidence_claim_ids, coordinate_status observed, backbone_ordered and fully_modeled true, exposure_evidence and occlusion_evidence. Read target.py only for schema compatibility, never to change the scientific outcome.
