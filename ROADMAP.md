# Hantaan Gc Binder Design: Overall Execution Roadmap

*Sunday, 29 November 2026*

## Purpose and current state

Build and run an auditable computational pipeline that designs and ranks single-chain protein binders against the purified Hantaan virus Gc ectodomain for the Adaptyv biosecurity track. This is a defensive protein-design project; no live virus or viral engineering is involved.

The repository currently contains research and planning documents only. There is no implemented environment, successful model run, candidate set, or measured throughput. The immediate priority is therefore a small end-to-end pilot, not large-scale generation.

Both the pitch video and ranked sequence submission are due at **12:00 GMT today**. Freeze the evidence available for the pitch at **08:30**, reserve **08:30–11:30** for production of the video, and **11:30–12:00** for upload and receipt checks.

## Success criteria

The work should produce:

1. A documented, validated target structure and epitope choice.
2. Real generated candidate sequences with complete provenance.
3. Reproducible structure predictions and candidate-level metrics.
4. A declared ranking policy that handles missing results and conflicting scores.
5. A best-first `name,sequence` CSV containing at most 50 eligible bare binder sequences.
6. A short tools-used note and a three-minute pitch based only on completed work.

Fifty sequences is a cap, not a quota. Do not fill the submission with unevaluated designs. Model confidence is not measured affinity, and predicted or measured binding to purified Gc does not establish viral neutralisation.

## Pipeline architecture

```text
5LJY Gc monomer + local 5LJZ comparison
  → verify target mapping, 3D8/A5 patches, and hotspots
  → RFdiffusion backbone generation
  → ProteinMPNN or SolubleMPNN sequence design
  → inexpensive liability, duplicate, and structural prefilters
  → Chai or Boltz target–binder complex prediction
  → ipSAE + pose recovery + intended-epitope checks
  → binder-alone self-consistency
  → multi-seed and second-model checks for finalists
  → developability, tag compatibility, novelty, and diversity
  → ranked CSV + evidence package + pitch
```

Use **RFdiffusion → ProteinMPNN/SolubleMPNN** as the primary generation route because it is established, hotspot-controllable, and available through hosted tooling. Add a small BoltzGen arm only if the primary route is working. Keep BindCraft and the full multi-model EGFR campaign off the critical path.

## Stage 1 — Freeze the target and provider contract

### Target preparation

- Download `5LJY`, `5LJZ`, and the UniProt `P08668` reference sequence.
- Identify chains and inspect `SEQRES`, coordinate-derived sequences, missing residues, mutations, and glycan records.
- Align each actual Gc chain to the assay reference, residues **649–1105**; do not assume PDB author numbering.
- Produce a residue-mapping table covering PDB identifiers, Gc numbers, UniProt numbers, missing coordinates, and mutations.
- Treat `5LJY` as an A5-stabilised extended intermediate, not genuine pre-fusion Gc or a proven match to the assay.
- Treat `5LJZ` as a W115H post-fusion trimer used for local comparison, not as the assay monomer.
- Record the expected soluble monomer, unknown assay conformation, N280 glycan, and unconfirmed His-tag placement explicitly.

### Epitope selection

- Map the full 3D8 peptide region, shorter i-strand region, and key residues separately.
- Extract A5 contacts at 4.0, 4.5, and 5.0 Å before removing A5 from the generation target.
- Compare both candidate patches across the structures for ordered coordinates, exposure, local geometry, surface coherence, glycan occlusion, and dependence on another domain or chain.
- Prefer the ordered **3D8 region** if it passes the declared structural checks; retain **A5/3G1** as the secondary site with its disorder risk stated.
- Select 3–6 exposed, non-occluded hotspot residues with verified PDB identifiers.
- Do not automatically reject a site because of trimer-specific occlusion in `5LJZ`; record conformation-dependent risk instead.

Write a machine-readable target configuration and a stage decision report. Large generation is blocked until the target parses, mappings validate, hotspots exist in the cleaned target, and a primary/secondary decision is recorded. If both sites remain unresolved, restrict generation to a canary and present the analysis honestly.

### Provider preflight

Run the smallest valid Tamarind job and record the account ledger before and after submission. Establish:

- Whether `numDesigns` counts as one job or multiple jobs.
- Whether `verify=true` creates additional billed jobs.
- How samples and seeds are counted.
- Job lifecycle, output locations, runtime, and failure behaviour.

Save redacted responses and job IDs; never save API keys or authorization headers. Missing API access is a Stage 2 blocker, not a reason to guess at budget semantics.

## Stage 2 — Prove one end-to-end pilot

Before scaling, run:

- Approximately 5–10 generated backbones.
- Several sequences per backbone.
- One complex prediction per pilot candidate.
- At least one binder-alone prediction.
- A5 as a positive control without supplying its known pose as a template.
- Clearly labelled computational decoys, such as cross-paired or shuffled binders; do not call them experimentally verified negatives.
- Automated extraction of prediction confidence, PAE/ipSAE, epitope contacts, and pose agreement.

The pilot must produce actual structures, sequences, metrics, logs, and a measured cost/throughput record. A successful-looking transcript is not evidence that a model ran. Investigate unexpected control behaviour before trusting candidate rankings.

## Stage 3 — Generate and prefilter candidates

Once the pilot passes:

- Generate approximately **100–200 backbones**, rather than committing to the older 500–2,000-candidate plan.
- Start with **60–100-residue**, cysteine-free miniproteins.
- Generate several sequences per backbone.
- Deduplicate exact and near-exact sequences and retain backbone provenance.
- Apply inexpensive filters before co-folding:
  - submission alphabet, length, and single-chain compliance;
  - homopolymers and low-complexity regions;
  - free cysteines;
  - malformed backbones and obvious clashes;
  - extreme charge and exposed hydrophobic patches;
  - redundant sequences and overrepresented backbones.

Reduce the pool to approximately **80–100 candidates** for primary complex screening. Preserve rejected candidates and their rejection reasons so downstream exclusion is auditable.

## Stage 4 — Screen and promote finalists

### Primary screen

Run one seed per candidate using Chai or Boltz and record:

- Intended epitope and hotspot engagement.
- Binder retention of the designed fold.
- Interface packing and obvious clashes.
- `ipSAE_min`, provided the implementation accepts the predictor's output.
- Pose agreement using DockQ or a declared interface-RMSD definition.
- ipTM/LIS as secondary diagnostics rather than affinity estimates.

Prefer the full soluble Gc monomer for scoring. If memory requires a domain crop during screening, disclose the crop and run a full-construct context and clash check on finalists.

### Finalist promotion

For approximately the top 20 candidates:

- Add two seeds, giving three predictions in total.
- Predict the binder alone and measure self-consistency with the designed backbone.
- Assess C-terminal tag occlusion and paratope interference.
- Use a second co-folder for the strongest subset if jobs permit.
- Run local alternate-structure checks against `5LJZ` for a small finalist subset.

Two-of-three seed pose agreement is a resource-management heuristic, not a validated binding threshold. Multiple seeds measure prediction stability, not experimental correctness, and related predictors are not fully independent validation.

## Stage 5 — Rank and package the submission

Apply a frozen decision hierarchy:

1. **Eligibility and completeness:** valid bare sequence, correct target construct, and completed required evaluations.
2. **Correct binding mode:** intended epitope engagement and recurrent pose across seeds.
3. **Foldability:** monomer confidence and structural self-consistency.
4. **Interface evidence:** ipSAE and pose agreement, compared within each instrument rather than by averaging incompatible raw model scores.
5. **Developability:** expression-related liabilities, aggregation risk, and tag compatibility.
6. **Novelty:** dated reference set, nearest match, alignment coverage, and metric definition.
7. **Portfolio diversity:** representatives from different sequence, backbone, and binding-mode clusters.

Candidates with missing required results rank below fully evaluated candidates; do not silently impute favourable scores. Submit fewer than 50 if that is all the evidence supports.

Final files:

```text
submission/ranked.csv       # name,sequence; best first; at most 50 rows
submission/TOOLS_USED.md
results/                    # candidate- and seed-level metrics and failures
figures/                    # real pitch-ready structures and plots
runs/                       # commands, configurations, logs, and provenance
```

## Compute plan

### Nebius — approximately $120

Start with one **L40S 48 GB** GPU. Use H100 only after a pilot demonstrates a genuine memory constraint or worthwhile speed improvement. Stop the VM when idle and account for CPU and storage charges separately.

| Allocation | Purpose |
|---:|---|
| $15 | Weight downloads, setup, and canaries |
| $45 | RFdiffusion/ProteinMPNN generation and regeneration |
| $35 | Co-folding overflow, custom scoring, and finalist checks |
| $25 | Failure, OOM, and retry reserve |

### Tamarind — 200 logical jobs

Adjust this ledger after measuring batch and sample semantics:

| Jobs | Purpose |
|---:|---|
| 10 | Provider and control canaries |
| 90 | One-seed primary complex screens |
| 40 | Two additional seeds for the top 20 |
| 20 | Monomer self-consistency for the top 20 |
| 20 | Second-model or alternate-conformation finalist checks |
| 20 | Retries and reserve |

If one job produces multiple samples, direct saved jobs toward complementary finalist validation rather than generating more unvalidated sequences.

## Adapting the EGFR prompt and skills

The EGFR prompt is primarily a model-agnostic scientific and workflow reference, not a hackathon runbook to execute verbatim.

Retain:

- Target and assay dossier before generation.
- Construct and chain validation.
- Control-based instrument checks and small canaries.
- Complete artifact and score provenance.
- ipSAE combined with pose recovery.
- Staged screening followed by extra seeds.
- Liability, novelty, diversity, and failure reporting.

Replace all target-specific facts with the Hantaan Gc construct, structures, epitopes, glycan, assay, and controls. Do not merely find-and-replace EGFR with Gc or assume EGFR thresholds transfer.

Defer Slack/Drive/subagent orchestration, mandatory generator quotas, three specific scoring models at five seeds for every candidate, mandatory optimisation rounds, and other campaign-specific obligations that do not improve the immediate evidence package.

Adaptyv's skill documents and tool commands can be read and adapted independently of Claude. Only plugin installation and portions of the agent orchestration are Claude-specific. The task should be described truthfully as defensive computational design against purified Gc; no wording workaround is needed.

## Immediate execution order

1. Implement and validate Stage 1 target preparation and residue mapping.
2. Complete the 3D8/A5 comparison and freeze hotspots.
3. Resolve Tamarind authentication and run the provider canary.
4. Run one real generation-to-score pilot and measure throughput.
5. Make the scale/reduce/stop decision from pilot evidence.
6. Freeze completed results at 08:30 and build the pitch only from those results.
