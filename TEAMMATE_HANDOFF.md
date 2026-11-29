# Hantaan Gc Hackathon: Teammate Handoff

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
