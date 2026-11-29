# Stage 1 implementation plan

Stage 1 should answer two independent questions: can we trace the assay
description back to the deposited records, and do we know what a provider
request costs? Deliver those answers separately. A successful provider job
does not validate a biological assumption; an unavailable account should not
hold up the reference audit.

This plan covers the reference audit, a record of the published site evidence,
and provider preflight. It stops short of selecting residue-level hotspots or
preparing a generation-ready input for the Hantaan fusion protein.

## 1. Freeze the inputs

Use a small Python CLI with separate `fetch`, `audit`, and `report` commands.
Use mmCIF rather than legacy PDB files so author and archive identifiers remain
distinct. Pin the parser and alignment library in a lockfile. No GPU or
provider credentials should be needed for this work.

- `fetch` acquires the two roadmap structure records (`5LJY`, `5LJZ`) and the
  UniProt `P08668` reference. Record the source URL, revision or release if
  available, retrieval time in UTC, and SHA-256 of each file in a manifest.
- Preserve raw bytes. If a new download differs, create a new snapshot rather
  than silently replacing the input to an old report.
- Keep assay claims in a separate, source-attributed file. Distinguish the
  expected soluble monomer from the unknown assay conformation; record the
  His-tag on the target and the unresolved tag placement.

Acceptance: with a populated cache, the audit runs offline. A digest mismatch
halts it before it produces a new report.

## 2. Audit the records, not just the visible atoms

Inventory polymer entities and chain instances before selecting the Gc chains
for the reference audit. Compare each deposited polymer sequence with the
declared assay reference interval (UniProt 649-1105, inclusive), then join the
mapping to coordinate observations. Starting from atom records alone would
lose precisely the unresolved residues the report needs to show.

Produce `residue_map.tsv` with one row per chain instance and reference
position, including explicit missing entries. Keep archive chain and sequence
IDs, author chain and residue IDs, insertion code, Gc-relative position,
UniProt position, expected and deposited residue, and coordinate status in
separate fields. Report construct-only insertions separately; do not force
them onto a reference position. Distinguish a substitution from a residue that
is in the deposited sequence but has no coordinates.

Emit `target_audit.json` with chain-level counts, sequence discrepancies,
deposited glycan annotations, and source references. Describe `5LJY` as an
A5-stabilised intermediate and `5LJZ` as a mutant post-fusion trimer used for
comparison. Do not infer the assay state or glycan occupancy from either
record. Record published A5 structural evidence separately from 3D8 peptide
mapping; the latter is not an observed antibody contact map.

Acceptance: each chain accounts for all 457 reference positions; every
reported coordinate identifier resolves back to the same input chain; an
ambiguous alignment is flagged rather than resolved by an assumed offset.
Test the failure modes with a small nonviral fixture containing an author
numbering offset, an insertion code, a substitution, and a coordinate gap.

## 3. Measure the provider contract independently

Start this in parallel with the audit if the account is available. Use a
provider-supplied nonviral example. Implement a dry run first; require explicit
approval of the request and its spend cap before a live submission.

1. Capture the starting ledger, submit the smallest supported baseline
   request, and save its job ID. Poll that ID to a terminal state. If submission
   times out, reconcile against job history before retrying to avoid a second
   charge.
2. Record queue time, runtime, terminal status, output inventory, and the
   settled ledger delta. Use an idle account or job-level receipts; concurrent
   charges make an account-level delta inconclusive.
3. The baseline cannot establish batch pricing. If approved and within budget,
   vary one of `numDesigns`, verification, samples, or seeds at a time against
   the same baseline. Record submitted requests, provider jobs, returned
   artifacts, and billed units as distinct counts. Mark untested combinations
   `unknown`; do not extrapolate to them.
4. Persist only allowlisted response fields. Exclude auth headers, keys, and
   signed output URLs. Exercise failure handling on mock responses rather than
   spending credits to induce a failure.

Acceptance: `provider_preflight.json` distinguishes observed, documented, and
unknown behavior. A dry run or mock must never be reported as a live result.
Missing credentials block hosted work, not the reference audit.

## 4. Produce the handoff

Generate `stage1_decision.md` from the stored artifacts, with independent
statuses for `reference_audit`, `site_review`, and `provider_preflight`. For
each, link the evidence, list unresolved questions, and state what they block.
Leave the site decision open unless a separate scientific review is recorded.
Do not expose a single green "Stage 1 passed" flag while any required decision
is open.

At the roadmap's 08:30 GMT evidence freeze, publish the completed artifacts
and the actual blockers, even if the provider ledger has not settled. Neither
an audited reference nor a successful provider example is a binder result.
