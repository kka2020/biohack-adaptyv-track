# Hantaan Gc Hackathon: Teammate Handoff

## Current outcome — fixed-target control complete, no design expansion

**Current state:** No provider jobs are active and no sequence is submission-ready. The four BoltzGen jobs produced 20 designs: 9 rejected and 11 hold, with none recommended. The 10-child BindCraft batch was cancelled by the user and confirmed stopped. Do not resume or resubmit any completed, rejected, or cancelled job.

**Target and evaluator reset:** The provisional 3D8 hypothesis is now Gc 245/246/247/248 because all four residues have alanine-scanning support and pass the existing exposure, coordinate, connectivity, and deposited-glycan checks. The older 234/235/237 choice included C237, which is disulfide-bonded to C103. The disulfide-aware target preserves identical atom coordinates plus ten `SSBOND` records and has SHA-256 `2201c133e74a86bd17785ad486c775381d1915d7a78297f77562bfa6b78043a0`. This is a stronger hypothesis, not an observed atomic 3D8 interface. See `artifacts/stage3/offline-reset/target_reset.json`.

**Fixed-target Boltz control:** One corrected Boltz 2.2.1 job, `stage3-gc-boltz-a5-fixed-2201c133`, completed in 217 seconds queued plus 76 seconds running. Its request digest is `b949e7d638b817acb1957837a2286d0e0b501936b43cf29021d1e03bb12ee021`. The input used the observed 374-residue Gc sequence and 242-residue tag-trimmed A5 sequence; the template contained only Gc chain A and no A5 pose. The archive and every member digest are verified.

**Interpretation:** The outcome is `contact_rule_passed_full_pose_uncertified`. Five of six A5 hotspots contact variable domains within 5 angstrom and 136 deposited contact pairs are recovered within their original cutoffs. However, target RMSD is 19.88 angstrom, target-aligned A5 variable-domain RMSD is 27.75 angstrom, and A5 interface RMSD is 16.61 angstrom. There are zero interchain heavy-atom pairs below 2 angstrom. ipSAE_interface is 0.253356 and ipTM is 0.686389, but confidence does not override the poor geometry or prove binding. See `artifacts/stage3/fixed-target-review/fixed_target_control_review.json`.

**Next step:** Review conformational divergence and define full-pose criteria before any design preflight. Contact recovery alone is too permissive. No generation, additional provider job, or submission CSV is authorized by the control result. All 222 tests, compilation, dependency checks, the Stage 1 audit, and digest checks pass. `AGENTS.md` contains the reproduction commands; `artifacts/stage3/latest.json` is the authoritative inventory.

The remaining Stage 3 and Stage 1 sections are retained as historical records. Where their execution status conflicts with this section, this section supersedes it; their scientific caveats still apply.

---

## Earlier Stage 3 update — bounded design funnel

**Current state:** Stage 1 target preparation and a reduced Stage 2 real pilot are complete. The two existing ProteinMPNN sequences are not recommended for submission. The no-MSA Chai A5 control failed to recover deposited target/complex geometry, so its zero-confidence results cannot be used as clean scientific rejection of candidates. These are negative computational results, not experimental binding measurements.

**New direction:** Stop repeating the single-backbone/no-MSA loop. The successor Stage 3 strategy uses four small BoltzGen design cells—protein binder and nanobody against each of two provisional epitope hypotheses—plus one parallel MSA-enabled A5 calibration control. BindCraft is fallback only. Large generation and expansion are not authorized.

**Targets:** The 3D8 234/235/237 set remains a provisional peptide-mapping hypothesis. The A5 set is the observed-contact path 85/86/94/95/97/100, selected using exact residue identities, fully modeled coordinates, CAR >= 0.2, connectivity, and deposited glycan non-occlusion. A5-stabilisation and unknown assay conformation remain explicit caveats. See `artifacts/stage3/pilot-preflight/target_sites.json`.

**Recommendation policy:** `config/stage3_pilot_policy.json` now separates format eligibility from scientific submission readiness. Final recommendation requires design-quality and epitope geometry checks, no severe clashes, limited target drift, plausible binder fold, independent interface evidence, and a second model or seed. Missing metrics cannot pass. The goal is up to five diverse supported sequences, not filling the 50-row submission cap.

**Preflight approval state:** All five normalized requests validate with one provider job each and no name collision. The total cap is five provider jobs, 20 raw designs, and eight final BoltzGen designs. Package normalized digest: `22fe549eda23ca378f3e47b20eb482d41e465137885c38afa5efc352344b5687`. Validation created zero compute jobs and did not itself authorize execution.

**Execution update:** The original A5 Chai job was accepted; all four original BoltzGen requests were rejected before job creation because normalized `frameworkInputType` is valid only with `scaffold: custom`. A separately approved correction removed only that field and received new digests. All four corrected BoltzGen jobs are now active. There are five actual provider jobs, nine submission attempts across original and corrected packages, and zero automatic retries. The MSA A5 control later completed with improved global confidence but failed known-pose recovery: ipSAE stayed zero, no deposited A5 contact pair was recovered within 10 angstrom, and all 23/24 apparent footprint hits came from purification tags rather than A5 variable domains. See `artifacts/stage3/a5-msa-review/a5_msa_review.json`. Chai is not a sufficient sole finalist validator. Follow `artifacts/stage3/pilot-live/live_status.json` and `artifacts/stage3/correction-live/live_status.json`. No additional candidate prediction, retry, expansion, or submission CSV is authorized.

**BoltzGen outcome and fallback:** All 20 returned designs were evaluated with verified archives. Nine were rejected for severe clashes and 11 hold for evidence; none is submission-ready or eligible for independent validation. See `artifacts/stage3/result-review/summary.json`. BindCraft required three separately approved normalized requests: a Bindome request rejected for licensing and a standard request rejected for custom-only normalized fields, both before job creation. The complete default-filter correction was accepted as `stage3-gc-bindcraft-3d8-fa020360` (receipt label `stage3-gc-bindcraft-3d8-fa020360 batch`). The batch exposed 10 child jobs, preserving its cap discrepancy. The user then cancelled the batch: `POST /stop-job` reported 11 stopped jobs, and the parent plus all 10 children are confirmed `Stopped`. The local resume process is also stopped. `cap_status` is now `cancelled_by_user`. Follow `artifacts/stage3/bindcraft-default-live/handoff.json`. Do not resume or resubmit the cancelled batch or start the new strategy without explicit approval.

**Strategy provenance:** Read `artifacts/stage3/strategy_provenance.json` for the evidence that caused the pivot, alternatives considered, policy/target/request digests, and approval boundary. `ROADMAP_STAGE3.md` records the successor execution plan, and `AGENTS.md` records reproduction commands. `artifacts/stage3/latest.json` is the authoritative immutable session inventory and resume pointer.

The remainder of this handoff is retained as the historical Stage 1 record. Where its execution status conflicts with this update, this update supersedes it; its scientific caveats still apply.

---

*Sunday, 29 November 2026 | Five-minute read | All times GMT*

## Abstract

**We have a research plan, not a working pipeline.** The challenge is to design a protein that binds purified Hantaan virus Gc, a surface protein involved in membrane fusion. No live virus is involved. We've scoped the problem and reviewed the plan, but implementation hasn't started: there have been no pipeline runs and no candidate sequences to rank.

**Both the three-minute pitch video and the ranked sequence submission are due at 12:00 GMT today.** That supersedes the older working brief's suggestion that sequences could follow later. We've reserved **08:30–11:30** for pitch prep and **11:30–12:00** for uploads. The sequence submission is at risk; don't plan the pitch around results we don't have.

## What We Know About the Biology

**A purified protein isn't the same as a viral spike.** Adaptyv tests the ectodomain of Gc, the part outside the viral membrane. For the top teams, the lab makes the submitted binders, measures whether they express, and tests whether soluble Gc binds to them. The assay target is expected to be a monomer, but the organisers deliberately leave its conformation unspecified. Knowing it's likely one protein molecule tells us how many subunits are present, not how its domains are arranged.

**Latest organiser update:** The purified Gc target has a His-tag. The update may mean the tag is at the N-terminus, but the older working brief says C-terminal, so placement is pending confirmation. This is a tag on the assay target, not on the binder sequences we submit.

**The reference structures are snapshots, not a match to the assay.** The original challenge PDF calls both structures post-fusion. The working brief corrects that: `5LJY` is an antibody-stabilised intermediate, while `5LJZ` is a post-fusion trimer. Published work shows where antibody A5 binds in a solved structure. For antibody 3D8, peptide mapping points to a region but doesn't show exactly how the antibody contacts Gc. These are published observations, not new results from our team. Our proposed binding site is still a hypothesis.

## What's Missing

The independent review's verdict: the rationale is plausible, but the plan isn't ready to support a ranking or a results pitch.

- **Execution:** No working environment, run, or measured compute throughput has been demonstrated. We can't estimate how many candidates could be evaluated by the deadline.
- **Evidence:** The proposed site hasn't been checked as planned, and there are no candidate predictions or experimental measurements.
- **Ranking:** The plan describes what we'd look at, but doesn't settle the controls, how to rank candidates when scores disagree or are missing, or what we'd compare against to assess novelty.

## What We Need Today

| Time | Deliverable or decision |
| --- | --- |
| Before 08:30 | Check the submission portal and ask the organiser what they'll accept if only a partial sequence set, or no sequence set, is ready. At 08:30, freeze what's actually available to show. |
| 08:30–11:30 | Script, rehearse, record, and export the three-minute pitch. A useful visual: purified Gc in the planned assay versus Gc on the virus, labelled as a schematic rather than a result. |
| 11:30–12:00 | Upload the video and any completed sequence submission; verify receipt before noon. |

**Sequence submission:** One best-first CSV with columns `name,sequence`, at most 50 entries, plus a short tools note. Each entry is one untagged chain of at most 250 standard amino acids. Fifty is a cap, not a target to fill with unevaluated entries.

**Pitch:** Judges look for rationale, computational evidence, novelty, and a clear pitch; lab results come later. Explain why binding purified Gc is worth testing, what the published evidence establishes, and what this team has actually done. If we have no candidate results at 08:30, say so: this is a proposal for a research or assay reagent, not a demonstrated binder or a treatment. Even measured binding to purified Gc wouldn't establish that a binder neutralises the virus.

*For more detail: [official track brief](Adaptyv-biosecurity-track-brief.pdf), [working context](ADAPTYV_TRACK_CONTEXT.md), and [independent review](INDEPENDENT_REVIEW.md).*
