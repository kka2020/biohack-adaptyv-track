# Stage 3 successor roadmap: bounded BoltzGen funnel

This successor records the next-action direction without modifying the digest-linked historical `ROADMAP.md` or its frozen Stage 2 policy provenance. The strategy decision and all source digests are recorded in `artifacts/stage3/strategy_provenance.json`.

## Why the direction changed

The reduced Stage 2 pilot produced real outputs but not submission-ready binders. One RFdiffusion backbone had no selected hotspot contact within 5 angstrom; both ProteinMPNN sequences had extreme charged-residue fractions and zero Chai ipSAE. Offline A5 reviews then showed that the no-MSA Chai control failed to recover deposited 5LJY target/complex geometry. The original full-construct footprint was reproducible but not pose-specific because purification-tag contacts alone satisfied its provisional rule. Repeating that loop would measure the same weaknesses without adding design diversity or candidate-specific evidence.

The Stage 2 `A_evaluated` tier remains an evidence-completeness label, not scientific submission readiness. The frozen Stage 3 successor at `config/stage3_pilot_policy.json` preserves integrity controls and adds scientific-recommendation and export gates.

## Current bounded pilot

- Four BoltzGen cells: protein binder and nanobody against each of two provisional epitope hypotheses. Refolding and ipSAE remain enabled, intermediates are retained, and binding-site adherence filtering is enabled without treating it as proof of adherence.
- One parallel MSA-enabled Chai A5 control calibrates the predictor but is not a serial gate for generation or an automatic rejection rule for candidates.
- The 3D8 set remains Gc 234/235/237 from peptide-mapping and alanine-scanning evidence. The A5 set is the connected observed-contact path 85/86/94/95/97/100, with fully modeled coordinates, CAR >= 0.2, and no deposited glycan within 4.5 angstrom. Both sites remain uncertified and assay-conformation caveats remain.
- Each BoltzGen request has five raw designs and two final designs. Protein binders use 90-120 residues, avoid the documented 73-76 memorization range, and omit cysteine. The total cap is five provider jobs, 20 raw designs, and eight final BoltzGen designs.
- BindCraft is fallback only if BoltzGen does not yield passing designs. Large generation, retries, variants, candidate prediction, and expansion are not authorized by this preflight.

## Evidence gates after execution

1. Verify archives, sequences, chain/residue identities, source digests, and job-cap compliance before scoring.
2. Apply design-quality, intended-epitope, clash, target-drift, binder-fold, and developability gates locally before buying independent predictions.
3. Require candidate-specific independent interface evidence and a second model or seed for final recommendation. Global confidence alone is insufficient, and null metrics never pass.
4. Rank only passing candidates using the frozen deterministic ordering. Export at most five sequences and at most two per backbone group. Seek diversity only where evidence supports it; never fill weak rows to meet a quota.
5. If no candidate passes, record that no submission-ready sequence exists. Any unvalidated fallback export is a separate explicit decision, not an upgrade of weak evidence.

## Preflight and approval state

`artifacts/stage3/pilot-preflight/target_sites.json` records the two target rationales and source digests. `artifacts/stage3/pilot-preflight/pilot_package.json` contains all normalized requests and per-request digests. All five requests validate with one requested provider job each and no existing job-name collision. Package normalized digest: `22fe549eda23ca378f3e47b20eb482d41e465137885c38afa5efc352344b5687`.

Validation created zero compute jobs. The package is `validated_pending_explicit_user_approval`; it is not execution approval. Before any submission, the user must approve the exact normalized requests and total cap. After any approved jobs complete, download and verify outputs and apply the frozen shortlist gates before requesting independent candidate predictions.

## Execution update

The original package was submitted after explicit approval. The A5 Chai control was accepted; all four original BoltzGen requests were rejected before job creation because normalized `frameworkInputType: structure` is accepted by submit-job only with `scaffold: custom`. Their rejected records remain under `artifacts/stage3/pilot-live/` and are not live model outputs.

A separate correction removing only that field received new normalized digests and explicit user approval. The correction package is `artifacts/stage3/pilot-correction-1/correction_package.json`, package normalized digest `957cf5c63daa88c6f75fdf471941448fac9e705fafbf1c61d0486759a51ec288`. All four corrected BoltzGen jobs were submitted once and completed under `artifacts/stage3/correction-live/`.

There were five actual provider jobs across the original and corrected packages, nine recorded submission attempts, and zero automatic retries. The four original BoltzGen rejections created no jobs. Their terminal records remain under `artifacts/stage3/pilot-live/` and `artifacts/stage3/correction-live/`. No additional candidate prediction, retry, expansion, or submission CSV is authorized.

The MSA-enabled A5 control completed with verified archives and two nonempty A3M alignments. Global fold-confidence metrics improved, but ipSAE remained zero, target RMSD remained 19.56 angstrom, and no deposited A5 contact pair was recovered within 10 angstrom. Full-construct proximity increased to 23/24 footprint residues only because purification tags account for all 23; mapped A5 variable-domain coverage is 0/24. The complete comparison is `artifacts/stage3/a5-msa-review/a5_msa_review.json`. Chai must not be the sole finalist validator, and no further repeated Chai control is justified.

All four corrected BoltzGen jobs completed with verified archives. The live result review evaluated all 20 returned designs, including the five raw designs per run rather than only the provider's final two. Nine candidates were rejected for severe clashes and 11 hold for evidence with design, epitope, target-drift, or fold weaknesses and no independent validation. No candidate is submission-ready and no independent prediction is justified by a passing shortlist. See `artifacts/stage3/result-review/summary.json`.

The predeclared BindCraft fallback required three separately approved normalized requests. The Bindome request was rejected before job creation because it requires a PyRosetta license. The first standard-BindCraft request was rejected before job creation because validation adds custom-only defaults that are invalid with default filters. The complete default-filter correction was accepted as batch `stage3-gc-bindcraft-3d8-fa020360` (receipt label `stage3-gc-bindcraft-3d8-fa020360 batch`). The batch exposed 10 child jobs, preserving its cap discrepancy. The user then cancelled the batch: `POST /stop-job` reported 11 stopped jobs, and the parent plus all 10 children are confirmed `Stopped`. The local resume process is also stopped. `cap_status` is now `cancelled_by_user`. Follow `artifacts/stage3/bindcraft-default-live/handoff.json`. Do not resume or resubmit the cancelled batch or start the new strategy without explicit approval.

`artifacts/stage3/latest.json` is the authoritative session inventory. It points to an immutable timestamped manifest with the complete strategy, evidence, approval, execution, code, documentation, and verification provenance.

## Offline reset and fixed-target control outcome

The offline reset supersedes the provisional 3D8 patch for any future canary. Gc 245/246/247/248 has four alanine-scanning residues and passes the existing exposure, coordinate, connectivity, and deposited-glycan checks. The older 234/235/237 patch included C237, which forms a disulfide bond with C103. The new target preserves the historical coordinates and adds all ten deposited `SSBOND` records; its SHA-256 is `2201c133e74a86bd17785ad486c775381d1915d7a78297f77562bfa6b78043a0`. See `artifacts/stage3/offline-reset/target_reset.json`.

The control-scoped policy is `config/stage3_fixed_target_control_policy.json`. One corrected Boltz 2.2.1 job used the observed 374-residue Gc sequence, 242-residue tag-trimmed A5 sequence, and a Gc-only chain-A template. Its request digest is `b949e7d638b817acb1957837a2286d0e0b501936b43cf29021d1e03bb12ee021`. It completed in 217 seconds queued plus 76 seconds running with one seed and one sample. The archive and every member digest are verified.

The offline result is `contact_rule_passed_full_pose_uncertified`:

- 5/6 A5 hotspots have variable-domain contact within 5 angstrom.
- 136 deposited contact pairs are recovered within their original cutoffs.
- Target RMSD is 19.88 angstrom, target-aligned A5 variable-domain RMSD is 27.75 angstrom, and A5 interface RMSD is 16.61 angstrom.
- No interchain heavy-atom pair is below 2 angstrom.
- ipSAE_interface is 0.253356 and ipTM is 0.686389, but these are confidence diagnostics, not affinity or full-pose proof.

Read `artifacts/stage3/fixed-target-review/fixed_target_control_review.json`. Contact recovery alone is insufficient for a design campaign. The next action is a successor review of conformational divergence and full-pose criteria; no generation, additional provider job, or submission CSV is authorized.

Verification: 222 tests, compilation, `pip check`, `stage1 audit`, and digest checks pass. Reproduction commands are in `AGENTS.md`.
