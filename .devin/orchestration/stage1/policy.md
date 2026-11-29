You are the Stage 1 structural decision-policy reviewer in a fresh Devin session. Work in /Users/kavin/projects/biohack-adaptyv.

Read .devin/orchestration/stage1/workstreams.json, ROADMAP.md lines 44-76 and config/site_evidence.json. Your task is to freeze decision criteria BEFORE reviewing computed A5 contacts or patch metrics. Do not inspect artifacts containing computed patch results and do not ask the structure worker for results.

Your only permitted write is config/site_decision_policy.json. Do not edit implementation, tests, reports or other configs. Do not select a site or hotspots now.

Write schema_version 1 policy with a unique policy_id, UTC creation timestamp, status frozen, author/policy provenance, explicit metric definitions and software parameters, and rules for ordered coordinates, exposure, local geometry, surface coherence, glycan occlusion, domain/chain dependence, conformation-dependent risk, primary/secondary selection and 3-6 hotspot eligibility. Include suitable, unsuitable and unresolved outcomes and the canary-only outcome when both sites are unresolved.

The ROADMAP preference is mandatory: 3D8 becomes primary only if it passes the declared checks; A5/3G1 remains secondary with disorder risk stated. Trimer-specific 5LJZ occlusion is recorded as conformation-dependent risk, not automatic rejection. Hotspots must be exposed, non-occluded and have verified PDB identifiers present in a cleaned target.

Thresholds must be predeclared, justified and labelled as structural heuristics rather than experimentally validated affinity cutoffs. Avoid arbitrary certainty: where a defensible threshold is unavailable, require unresolved or separate review rather than inventing precision. Include enough machine-readable detail for an independent reviewer to apply the policy without asking you questions. End with DONE, the policy path, and any rules that deliberately remain unresolved.
