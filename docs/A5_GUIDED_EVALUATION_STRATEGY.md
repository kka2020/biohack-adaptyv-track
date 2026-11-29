# A5-guided design and evaluation strategy

Created: 2026-11-29T06:55:13Z
Status: **Provisional strategy and evaluation guide updated with the fixed-target control outcome; no binding evidence or provider-job authorization**

## 1. Purpose

Use the experimentally observed A5–Gc complex as a **reference ruler** for designing and evaluating binders, rather than asking one prediction model to rediscover the answer and then trusting its confidence score.

A5 is an antibody known to bind Gc. Its deposited complex provides experimentally observed contact geometry. The assay protein's exact conformation remains unknown, so that geometry is a provisional design guide—not a universal binding rule or proof of assay compatibility.

## 2. What went wrong in the earlier attempts

### One backbone provided almost no diversity

A backbone is the protein's 3D scaffold. The Stage 2 pilot produced one real 70-residue backbone. It had no selected hotspot contact within 5 Å, so tight intended-interface packing was unproven. One backbone could not provide meaningful design diversity.

The two ProteinMPNN sequences then had high charged-residue fractions and composition liabilities. They were real generated sequences, but not evidence of binding.

### The no-MSA Chai control failed its known-answer test

The A5 control was intended as a unit test with a known answer: if the pipeline worked, it should recover something close to A5's observed arrangement on Gc.

The no-MSA Chai prediction did not recover the deposited target/complex geometry. Its apparent contact footprint was misleading because purification-tag contacts alone could satisfy the earlier rule. Important known contact pairs were poorly recovered. High inter-chain predicted error produced ipSAE 0.

This was not just a scoring-parser problem. The predicted pose itself was wrong.

### MSA improved some scores without fixing the pose

MSA means multiple sequence alignment: extra evolutionary information from related protein sequences. The MSA-enabled control improved global fold-confidence metrics and lowered average positional error, but it still produced:

- ipSAE 0
- Zero recovered deposited A5 contact pairs within 10 Å
- No recovery of the known A5 pose

Some interface-alignment measurements were worse than in the no-MSA attempt. The apparent overall contact footprint was again produced by purification tags rather than mapped A5 variable domains.

The exact reason for the continuing failure is unresolved. It is not proof that A5 cannot bind or that all new candidates cannot bind.

### Completion was confused with scientific readiness

`A_evaluated` meant evidence was complete, not that it was favourable. A completed provider job, a valid sequence, or a high model-confidence score does not establish binding, affinity, specificity, expression, or viral neutralisation.

## 3. Work backwards from the control

Use A5 in two separate ways.

### Arm A: A5-derived construct candidates

Evaluate an A5-derived construct before relying on entirely new designs.

The deposited A5 construct has 281 residues, partitioned by the pose review into:

- 220 variable-domain residues
- 22 other nonvariable residues
- 39 purification-tag residues

Removing only the 39 tag residues would leave 242 residues, below the 250-residue submission cap. This is a candidate for evaluation, **not** a submission-ready sequence. The remaining 22 residues also need structural review before deciding what else can be removed.

Tag removal may alter expression, folding, or binding. Competition eligibility and novelty also need separate review.

### Arm B: A5-geometry-guided new designs

Use the observed A5 contact map to evaluate BoltzGen, BindCraft, or other candidates:

- Target the observed Gc patch, including the selected connected residues 85, 86, 94, 95, 97, and 100.
- Require plausible access to the intended patch.
- Compare candidate contact pairs with the deposited A5 contact pairs.
- Exclude purification-tag contacts from epitope evidence.
- Check binder fold, target drift, interface packing, clashes, and developability separately.
- Compare poses using the same reference geometry.

These measurements do not depend on Chai, MSA, or ipSAE.

## 4. Control-derived heuristics

These are provisional design checks, not binding thresholds.

| Check | Why it matters |
|---|---|
| Selected hotspot is present with observed coordinates | Prevents aiming at a nonexistent or mismatched residue |
| Hotspot is exposed and not glycan-obstructed in the deposited structure | Gives the candidate physical access to the site |
| Candidate approaches the observed A5 patch | Tests the intended binding region |
| Several intended contacts are within 5 Å | Tests close packing without calling it affinity |
| No binder–target heavy-atom pair is below 2 Å | Rejects severe clashes |
| Target core stays close to the deposited shape | Prevents success through target distortion |
| Binder-alone refold is consistent | Checks that the design itself is coherent |
| Tags do not explain the apparent contact | Prevents a misleading positive result |
| Deposited A5 contact-pair recovery is measured | Compares directly with the known control |

Distance alone is insufficient. Residue identity, tag identity, and pose recovery also matter.

## 5. A5-based evaluation scorecard

| Layer | What to measure | What it catches |
|---|---|---|
| Identity | Exact sequence, chain boundaries, residue numbering, target and output digests | Wrong chains, wrong residues, or wrong input joins |
| Binder fold | Binder-alone refold, backbone consistency, and A5 variable-domain shape | A sequence unlikely to fold into the intended binder |
| Target integrity | Target-core RMSD after alignment | A candidate that wins by distorting Gc |
| Intended pose | Direct target-aligned RMSD and deposited A5 contact-pair recovery | Contacts in the wrong place |
| Physical interface | Severe clashes, packing, contact distances, glycan obstruction, and tag-specific contacts | Bad packing and misleading tag contacts |
| Independent prediction | A separately reviewed predictor, model, or seed using the same geometric checks | Model-specific or seed-specific failure |
| Developability | Charge, hydrophobicity, complexity, aggregation, expression, and tag risks | A shaped but impractical candidate |
| Experimental checks, if available | Expression, SEC, and purified-Gc binding assays with A5 and decoy controls | Actual expression and binding rather than prediction |

RMSD means how different two shapes are after alignment. Lower is generally better, but it is not an affinity measurement.

### What not to rely on alone

- ipSAE
- pLDDT or design pTM
- One seed or one model
- Overall contact count
- Model agreement by itself
- ProteinMPNN confidence
- A5-like appearance without contact recovery

A candidate need not reproduce every A5 contact to be interesting. It should have a plausible intended interface, not merely be close to some part of Gc.

## 6. Controls to include alongside candidates

- **Deposited A5 complex:** the geometric reference
- **A5-derived construct:** tests whether trimming changes fold or interface behavior
- **Reversed-sequence decoy:** checks for obviously nonspecific scoring
- **Tag-only decoy:** checks whether tags alone can create a misleading footprint
- **Cross-paired or patch-mismatched decoys:** checks whether the evaluator rewards any contact rather than the intended contact

These are computational counter-screens, not experimentally verified negatives.

## 7. Applying the scorecard to the current 20 BoltzGen designs

The current result review contains 20 real designs:

- **9 rejected for severe clashes**
- **11 holding for evidence**
- **0 ready for independent validation or submission**

Do not rescue them because they have one attractive score.

One example has design pTM 0.8349, which sounds strong, but filter RMSD is 15.51754 Å and target-core drift is 3.802836 Å. Those are different warning signs, and high pTM does not cancel them. Independent-interface and confirmation metrics are still missing.

For the 11 holds:

1. Identify whether the main problem is fold, target drift, intended contacts, or missing independent evidence.
2. Keep severe-clash rejects out.
3. Require direct A5-reference geometry checks before independent prediction.
4. Add a separately reviewed alternative predictor or additional seed/model evidence only for candidates that pass those checks.
5. Apply the same scorecard to the BindCraft fallback rather than using it to bypass evaluation.

## 8. Experimental evaluation, if available

The strongest follow-up checks would be:

1. Can the candidate be expressed?
2. Does it behave as one coherent species, for example by SEC?
3. Does it bind purified Gc in a direct assay alongside A5 and decoy controls?

Even then, binding to purified Gc would not prove viral neutralisation.

## 9. Decision rules

- Reject severe integrity, identity, provenance, eligibility, and clash failures.
- Missing required metrics produce `hold_for_evidence`, not zero or favourable imputation.
- Weak metrics produce `unvalidated_fallback`, not automatic rejection and not submission readiness.
- A5 calibration failure does not automatically reject a candidate, but Chai cannot serve as the sole finalist validator.
- Independent-interface and second-model/seed requirements still apply to `submission_recommended`.
- No real submission CSV or fallback export is authorized by this document.

## 10. BindCraft outcome

The accepted BindCraft batch exposed 10 child jobs. The user cancelled it before completion: `POST /stop-job` reported 11 stopped jobs, and the parent plus all 10 children are confirmed `Stopped`. The local resume process is also stopped. No BindCraft candidate was generated or promoted from that work. Follow `artifacts/stage3/bindcraft-default-live/handoff.json`; do not resume or resubmit the cancelled batch.

## 11. Reference reset and fixed-target Boltz outcome

The A5 reference package now exists under `artifacts/stage3/a5-reference-reset/`. It maps the six selected hotspots to deposited parental A5 variable-domain contacts while keeping the tag-trimmed construct on hold. The reset BoltzGen review uses `computed_provisional` evidence labels and enforces recorded liability violations. These changes do not rescue the 20 existing designs: the outcome remains 9 rejected, 11 hold, and no submission recommendation.

The future 3D8 hypothesis is now Gc 245/246/247/248. The disulfide-aware target has identical atom coordinates to the historical target plus ten `SSBOND` records and SHA-256 `2201c133e74a86bd17785ad486c775381d1915d7a78297f77562bfa6b78043a0`. C237's disulfide bond to C103 is explicitly preserved. See `artifacts/stage3/offline-reset/target_reset.json`.

One corrected Boltz 2.2.1 control used the observed 374-residue Gc sequence, 242-residue tag-trimmed A5 sequence, and a Gc-only chain-A template. It completed with request digest `b949e7d638b817acb1957837a2286d0e0b501936b43cf29021d1e03bb12ee021` and a verified archive. Its result illustrates why contact counts cannot be the sole pose criterion:

- 5/6 hotspots contact A5 variable domains within 5 Å.
- 136 deposited pairs are recovered within their original cutoffs.
- Target RMSD is 19.88 Å, target-aligned A5 variable-domain RMSD is 27.75 Å, and A5 interface RMSD is 16.61 Å.
- No interchain heavy-atom pair is below 2 Å.
- ipSAE_interface is 0.253356 and ipTM is 0.686389, but these do not establish full-pose recovery or binding.

The result is therefore `contact_rule_passed_full_pose_uncertified`, not a validated prediction pipeline. Read `artifacts/stage3/fixed-target-review/fixed_target_control_review.json`. No design expansion is justified until conformational divergence and full-pose criteria receive a separate successor review.

## 12. Evidence sources

- Stage 2 A5 pose review: `artifacts/stage2/a5-pose-review/pose_review.json`
  SHA-256: `e00b27e88798e0f3a6f9bb872ec5d18f396e96cb5d4a37b50825d9456225ef28`
- Stage 3 MSA review: `artifacts/stage3/a5-msa-review/a5_msa_review.json`
  SHA-256: `a946a777b3ee2771ee860b7c5752718d33ddb87aa93811578ff2895b05ba617e`
- Current BoltzGen evaluation: `artifacts/stage3/result-review/evaluation.json`
  SHA-256: `843d75e477840489112b81bdf7330471de3d461f7a216c5c4cd99d2113465f3a`
- Candidate records: `artifacts/stage3/result-review/candidate_records.json`
  SHA-256: `a79a385d9ee6bdd6b3e8e80bb7b1022a2c6d72644b0a1f3d3d0434cd5c299906`
- BindCraft package: `artifacts/stage3/bindcraft-fallback/fallback_package.json`
  SHA-256: `02d67383d93631e01da3e4d48a45449d3d5f0dcc3e64984a34c7268d13375414`
- Target structure: `artifacts/stage1/audit-e293c149206e3e48/target_hackathon/target_5LJY_gc.pdb`
  SHA-256: `fa02036018aab98515dccf313ce8476b2092621b999e6d0bc7fcbfdab0ab40e6`

The implementation-facing artifact layout is specified in [A5_REFERENCE_PACKAGE_SCHEMA.md](A5_REFERENCE_PACKAGE_SCHEMA.md).
