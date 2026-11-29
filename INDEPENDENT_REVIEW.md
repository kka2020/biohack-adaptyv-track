# Independent Review of the Hantaan Gc Design Plan

- **Reviewer:** GPT-6.1 Terra XHigh, launched as a fresh Devin CLI session
- **Review date:** 2026-11-29
- **Reviewed document:** `ADAPTYV_TRACK_CONTEXT.md`
- **Scope:** Read-only assessment against rationale, in silico evidence, novelty, pitch/demo quality, and feasibility
- **Important context:** No candidates were assumed to have been generated. The reviewer did not independently re-verify the document's cited sources.

## Overall Verdict

The document is a thoughtful research brief, not yet a judging-ready design plan. It identifies important uncertainties, but it does not report candidate-level results or specify enough of the evaluation and ranking procedure to make its promised decisions reproducible. This review assesses the plan in `ADAPTYV_TRACK_CONTEXT.md`; it does not assume candidates have already been generated.

| Category | Score / 5 | Assessment |
|---|---:|---|
| Rationale | 3 | Well motivated, but the preferred site and assay conformation remain hypotheses. |
| In silico evidence plan | 2 | Appropriate checks are named, but controls, thresholds and decision rules are incomplete. |
| Novelty plan | 2 | The principle is sound; the reference set and metric are unspecified. |
| Pitch readiness | 2 | The narrative is promising, but no candidate-level evidence or demo is reported. |
| Feasibility | 2 | The proposed volume and schedule lack a demonstrated compute budget or throughput. |

Feasibility is scored separately at your request; §1 lists four judging criteria, not feasibility as a distinct category. Evidence labels below reflect the document’s cited sources and reported organiser guidance; I did not independently re-verify those sources.

**Evidence status:** The A5 complex and 3D8 peptide mapping are presented as published observations. Submission limits and assay setup are reported organiser requirements. Choosing 5LJY, a domain-local site, and cysteine-free miniproteins are design heuristics—not established winners. The assay’s exact conformation, candidate binding, and predictive thresholds remain unsupported assumptions.

## Critical Issues

- **The preferred epitope has not yet passed its own stated test** (§3.2, §4.1–4.4). The 3D8 evidence is peptide mapping, not a resolved Gc–3D8 interface. The plan does not report the proposed geometry, exposure, missing-residue or glycan comparison. Calling the region primary is defensible only as a provisional hypothesis.
- **Two structures do not establish assay robustness** (§3.2, §6.3). 5LJY is A5-stabilised; 5LJZ is an acidic, mutated post-fusion trimer. Local agreement between these snapshots would not establish the assay’s conformation or its population. Conversely, a trimer-specific occlusion should not automatically disqualify a site on the expected monomer. Site-level similarity also does not establish that a particular binder fits both contexts.
- **The ranking framework names properties but does not make decisions** (§6.1–6.7). It lacks quantitative gates, score aggregation, missing-data rules, tie-breaks and a way to reconcile conflicting signals. The displayed “+” list sounds rigorous but cannot produce a reproducible ranking.
- **The schedule is not supported by a resource model** (§5, §9). Generating roughly 500–2,000 initial candidates and then predicting, repeating and independently checking them in the proposed windows may be feasible on some hardware, but no hardware, throughput, failure rate or cost is specified. Running the positive control only after generation also risks discovering a pipeline problem too late.
- **The submission-ready story is unresolved** (§1, §9). The pitch is judged before later laboratory results, yet the document reports no candidate-level figures or completed checks. Confirm the pitch and sequence deadlines separately; continued post-hackathon work cannot be assumed to repair a pitch already judged.

## Major Weaknesses

- **Controls are inadequate** (§6.4). A5 is useful, but one known, differently sized binder cannot calibrate miniprotein scores or false-positive rates. Its known pose must not leak into a purported prediction test. Add relevant verified negative controls and, where available, format-matched positives; label unverified computational decoys as such.
- **Self-consistency is not independent validation** (§6.1–6.4). AF2-based generation followed by AF2-based checking can reward shared biases. Different seeds measure variability, not independence; different predictors may also share training data or templates. Specify the number of runs, pose-agreement definition, handling of failed runs, and which genuinely complementary checks are available. Confirm that the chosen ipSAE implementation accepts the predictor’s outputs; do not compare uncalibrated scores across models.
- **Novelty is not operationalised** (§1, §6.6). Similarity to A5 alone cannot establish broad novelty. Specify dated, versioned sequence or structure reference sets; report the nearest match, alignment coverage and the metric’s definition. Short proteins and low-complexity alignments need special care. A novelty metric does not establish functional novelty or freedom to operate.
- **Developability and tags remain largely qualitative** (§6.5, §7). Predicted solubility, charge and exposed hydrophobicity are risk indicators, not proof of expression. A C-terminus pointing away from the interface is insufficient by itself to establish compatibility with the linker, tag and sensor. The CSV has no documented per-candidate tag-placement field, so confirm how an N-terminal request would actually be conveyed. A non-expressing construct may make binding unassessable; “scores zero experimentally” is stronger than the evidence given.
- **Cropping can create false opportunities** (§7). Any candidate assessed on a cropped target needs a full-construct context check for clashes, artificial surfaces, omitted domains and target-tag interference. A clean SEC trace alone also does not establish the assay protein’s atomic conformation.

## Minor Improvements

- Keep fpocket, FTMap and ConSurf optional; none is necessary to establish a protein-binding epitope, and they can consume time better spent on controls.
- Treat the proposed 4.5 Å A5 contact cutoff as a contact definition, not evidence of energetic hotspots.
- Record model and database versions, inputs, seeds, template settings, failures and compute time so figures and rankings are reproducible.

## Strengths Worth Preserving

- The distinction between the 5LJY intermediate and genuine pre-fusion Gc, and the explicit uncertainty about the assay.
- The separation of peptide-mapped 3D8 evidence from the structurally observed A5 interface.
- The recognition that binding is not neutralisation, that the assay is not a virion, and that prediction confidence is not affinity.
- The practical attention to bare-sequence submission, binder immobilisation, format compatibility and portfolio diversity.

## High-Level Revisions

### Necessary

1. **Resolve site selection first.** Compare matched local residues in both structures using a defined local alignment, geometry and exposure measures; separately record missing coordinates, glycan uncertainty and trimer-dependent occlusion. Classify each site as suitable, unsuitable or unresolved under predeclared criteria. Do not treat either structure as ground truth for the assay.
2. **Preflight the evaluation before scaling.** Test the pipeline on A5 without supplying its known binding pose, plus available relevant positive and negative controls. Benchmark a small pilot to set a realistic compute budget and decide whether to scale, reduce scope or stop.
3. **Freeze a decision policy.** Enforce the reported submission constraints as hard gates; define measurable fold, interface, recurrence and tag-risk criteria, including how missing results are handled. For example, a provisional triage rule could require the intended pose in at least two of three seeded predictions under a prespecified agreement criterion. That is a resource-management rule—not a validated binding threshold. Calibrate thresholds on relevant controls where possible; otherwise label them uncalibrated and avoid performance claims.
4. **Rank for the tested prefixes.** First exclude ineligible designs, then rank assessable candidates by a declared, reproducible hierarchy of robustness and risk. Use the best qualified representative of each defined cluster before adding close variants, with a stated exception for substantial quality differences. Apply this to the likely top 20 or 30, not just the full 50. Do not treat novelty as a proxy for binding.
5. **Make novelty and the demo auditable.** Choose and document a reference set and metric before comparing candidates. Show only completed predictions, controls and limitations; explicitly mark unavailable evidence.

### Optional enhancements

- Add a complementary predictor and candidate-level alternate-conformation checks for a shortlist, while acknowledging correlated model biases.
- Explore a second epitope or binder format only if it passes the same evaluation and does not compromise the primary evidence package.

## Honest Pitch

“We propose computationally designed binders to the purified Hantaan Gc ectodomain as potential research or assay reagents. Our starting model is a neutral-pH Gc monomer structure, but we do not know that it matches the assay conformation. We will prioritise a peptide-mapped region only if its accessibility and geometry withstand comparison with the available structures, then evaluate candidate folds, interfaces, prediction reproducibility, expression-related risks, tag compatibility and novelty. The plan does not yet report candidate-level results or measured binding. Any predictions will be hypotheses, not evidence of neutralisation or therapeutic activity; selected designs would require the organiser’s subsequent testing.”
