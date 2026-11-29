# Hantaan Gc Hackathon: Implementation Handoff

*Sunday, 29 November 2026 | All times GMT*

## Current implementation outcome

The repository now contains a tested Stage 1–3 implementation, real provider outputs, offline analyses, and explicit approval/provenance controls. No provider jobs are active and no sequence is submission-ready.

The four BoltzGen jobs produced 20 designs: 9 rejected and 11 hold, with none recommended. The 10-child BindCraft batch was cancelled and confirmed stopped. The offline reset selects provisional 3D8 residues 245/246/247/248 and preserves all ten deposited disulfide annotations in target `2201c133e74a86bd17785ad486c775381d1915d7a78297f77562bfa6b78043a0`.

One corrected fixed-target Boltz 2.2.1 control completed with request digest `b949e7d638b817acb1957837a2286d0e0b501936b43cf29021d1e03bb12ee021`. Its result is `contact_rule_passed_full_pose_uncertified`: 5/6 hotspots and 136 deposited pairs are recovered, but target RMSD is 19.88 Å and A5 interface RMSD is 16.61 Å. The custom Gc template was used, and no interchain heavy-atom pair is below 2 Å. ipSAE_interface 0.253356 and ipTM 0.686389 do not establish full-pose recovery or binding.

Do not start a design campaign from the contact count alone. The next action is a successor review of conformational divergence and full-pose criteria. See `artifacts/stage3/fixed-target-review/fixed_target_control_review.json`, `artifacts/stage3/latest.json`, `TEAMMATE_HANDOFF.md`, `ROADMAP_STAGE3.md`, and `AGENTS.md` for the current evidence and reproduction commands. All 222 tests and offline verification pass.

The remainder of this document is the historical pre-implementation handoff.

---

*Sunday, 29 November 2026 | Five-minute read | All times GMT*

## Historical abstract

**Think of this as an ML project with a spec and a design review, but no first run.** The goal is to submit protein sequences predicted to bind purified Hantaan virus Gc. Implementation hasn't started: this directory has docs only, with no notebook, reproducible environment, run logs, candidate sequences, or scores. The critical path isn't writing the CSV. It's producing candidates and having enough evidence to rank them.

**Both deliverables are due at 12:00 GMT today:** a three-minute pitch video and the ranked sequence submission. The older plan's suggestion that sequences could come later no longer applies. Reserve **08:30–11:30** for pitch prep and **11:30–12:00** for upload and receipt checks. With no measured throughput, there's no credible ETA for the sequence set yet.

## The Pipeline on Paper

Read this as a map of the outputs each stage owes the next, not as a list of jobs that have run.

| Stage | Output | Where we stand |
| --- | --- | --- |
| Define the input | A documented assumption about which structural model represents the purified assay target | Reference structures exist. The preferred model is a proxy: the organisers deliberately leave the assay conformation unspecified. The proposed binding site is still provisional. |
| Generate candidates | Candidate IDs and proposed sequences, with a record of the run that produced them | Nothing generated. No working environment, GPU allocation, or successful run is documented. |
| Evaluate candidates | Model predictions, confidence scores, and a record of failed or missing evaluations | No results. The review flags incomplete controls and cautions against treating agreement between related models as independent validation. |
| Rank and export | A repeatable best-first ordering, the CSV, and a short tools-used note | The file format is defined; the decision rules aren't. We don't yet have a policy for conflicting scores, missing data, or novelty comparisons. |

## Where the Plan Can Fail

- **Input mismatch.** The lab measures binding to soluble Gc. A reference structure is one snapshot, not ground truth for the assay. The latest organiser update confirms that Gc carries a His-tag and may mean N-terminal placement; the older brief says C-terminal, so don't treat the end as confirmed. That tag is on the assay target, not the submitted binder.
- **Proxy metrics aren't labels.** Model confidence is not measured affinity. Multiple seeds tell you about stability under reruns, not whether the prediction is correct. Even a later lab binding result wouldn't establish neutralisation.
- **The schedule is a guess.** The review found no measured runtime, queue time, failure rate, or throughput. An estimate for generation alone misses setup, evaluation, retries, and export. Don't budget time as if the planned candidate count were a benchmark.

## What to Do Before 08:30

1. **Resolve the practical dependency.** Ask the organiser whether a supported workflow and compute are available today, and what they accept if the sequence set is incomplete. The docs give a maximum of 50 entries, not a confirmed minimum.
2. **Separate demo plumbing from the science.** A format-only CSV checker or a mock-data demo is independent of model output. The submission is `name,sequence`, best first, with at most 50 single-chain entries of at most 250 standard amino acids each, no tags, plus a short tools note. A checker can catch formatting errors; it can't tell you whether a sequence binds. Keep mock data out of the submission and label it on-screen.
3. **Make the go/no-go call at 08:30.** Freeze the evidence for the video. If there are no real results, show the intended data flow and explain where it stopped. Spend the next three hours scripting, recording, and exporting; upload whatever the organiser has confirmed they can accept by noon.

*Sources: [official track brief](Adaptyv-biosecurity-track-brief.pdf), [working context](ADAPTYV_TRACK_CONTEXT.md), and [independent review](INDEPENDENT_REVIEW.md). For the biochemistry-focused version, see the [teammate handoff](TEAMMATE_HANDOFF.md).*
