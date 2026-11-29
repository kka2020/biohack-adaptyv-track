# Stage 1 decision

Generated: `2026-11-29T05:12:16Z`  
Run: `audit-e293c149206e3e48`

Stage 1 status: **COMPLETE_PROVISIONAL**

This handoff keeps reference, scientific-site, and provider decisions independent. It is not a binder result or evidence of measured binding.

## Independent statuses

| Workstream | Status | Evidence | What remains blocked |
|---|---|---|---|
| Reference audit | **PASS** | [target_audit.json](target_audit.json), [residue_map.tsv](residue_map.tsv) | No residue-mapping blocker; assay conformation remains unresolved. |
| Site review | **PROVISIONAL_USABLE** | [site_decision_review_hackathon.json](../orchestration/site_decision_review_hackathon.json) | Provisional canary only; scientific caveats remain. Large generation and live provider submission are separately controlled. |
| Provider preflight | **COMPLETE** | [integration_summary.json](provider_account/integration_summary.json) | Unobserved provider pricing, batch semantics, and scale decisions remain unknown. |

## Reference audit

| Structure | Deposited Gc chain | Reference positions | Observed | Deposited without coordinates | Absent | Sequence discrepancies |
|---|---|---:|---:|---:|---:|---:|
| 5LJY | label `A` / author `A` | 457 | 374 | 83 | 0 | 0 |
| 5LJZ | label `A` / author `A` | 457 | 410 | 47 | 0 | 1 |

### Structural interpretations

- **5LJY:** A5-stabilised extended intermediate; not genuine pre-fusion Gc or a proven assay conformation.
- **5LJZ:** W115H mutant acidic-pH post-fusion trimer used for local comparison; not the assay monomer.
- Deposited glycan annotations are recorded in `target_audit.json`; they do not establish assay occupancy.
- The complete source URLs, releases/revisions, retrieval times, and SHA-256 digests are in `target_audit.json`.

## Published site evidence

- **5LJY_interpretation:** 5LJY is an A5-stabilised extended intermediate, not genuine pre-fusion Gc or a proven match to the assay conformation. Sources: PMID:27783711, PMID:32937107.
- **5LJZ_interpretation:** 5LJZ is a W115H mutant acidic-pH post-fusion trimer used only for local comparison. Sources: PMID:27783711.
- **A5_complex:** The 5LJY complex provides experimentally observed A5 binding geometry; it is distinct from peptide mapping. Sources: PMID:27783711.
- **3D8_mapped_peptide:** The mapped 3D8 peptide is not an observed atomic antibody contact footprint. Sources: PMID:22933664.
- **3D8_i_strand:** The shorter i-strand region is related to, but not interchangeable with, the full mapped peptide. Sources: PMID:27783711.
- **3D8_key_residues:** Reported important residues are evidence from peptide/alanine scanning, not an observed contact map. Sources: PMID:22933664.
- **N280_glycosylation:** Gc N280 is a published N-linked glycosylation site; neither deposited records nor this claim establish assay glycan occupancy. Sources: PMID:27783711.

A provisional-use computational review was completed; it is not site certification or experimental binding evidence.

## ROADMAP Stage 1 completion evidence

- A5 contacts were computed before A5 removal at 4.0/4.5/5.0 Å; 4.0 Å: 19 residues, 4.5 Å: 24 residues, 5.0 Å: 25 residues. [Contacts](structure_release/a5_contacts.json)
- Twelve patch records include coordinate, exposure, local-geometry, coherence, glycan and chain evidence. The digest-recorded evaluation target is `fa02036018aab98515dccf313ce8476b2092621b999e6d0bc7fcbfdab0ab40e6`. [Metrics](structure_release/patch_metrics.json)

| Roadmap outcome | Status | Evidence |
|---|---|---|
| A5 contact extraction | **COMPLETE** | 173 contact rows passed identifier round-trip validation. |
| Structural patch comparison | **RECORDED** | Raw metrics are complete; domain dependence remains unresolved. |
| Primary/secondary review | **PROVISIONAL_USABLE** | 3D8: unresolved; A5/3G1: unresolved; primary: none recorded; secondary: A5_3G1. |
| Hotspot selection | **PROVISIONAL_SET** | 3 provisional hotspots; no set was fabricated. |
| Machine-readable target | **CANARY_INPUT_READY** | [target_config.json](target_hackathon/target_config.json); generation_authorized=true; live_provider_authorized=false. |

Provisional-use review: [site_decision_review_hackathon.json](../orchestration/site_decision_review_hackathon.json). The matrix scope is `canary_only`, and canary_authorized=true. Only the exploratory canary is authorised; site certification, large generation, and live provider submission remain separate.

### Provisional-use caveats

- This is a provisional target for a small computational canary, not proof that the site is suitable or that any binder will work.
- The exact structural domain boundaries are incomplete, so we have not proven that this patch stays together when Gc changes shape.
- The two reference structures were not compared with the full matching accessibility calculation, so robustness across Gc shapes remains uncertain.
- The 3D8 evidence is peptide mapping and alanine scanning, not an observed atomic antibody contact map.
- The three residues pass the declared exposure screen, but their measured accessibility is close to its heuristic threshold.
- Glycan non-occlusion applies only to the deposited structures; the assay sugar coating at N280 is unknown.
- The purified assay protein's exact shape and tag placement are unknown.
- The policy change was made after reviewing the original blockers because this is a hackathon; it is not a pre-registered scientific threshold.
- This usability review is not independent scientific certification because the same agent implemented the successor-policy handling.
- Large generation and live provider submission remain blocked until their separate approvals.

Explicit coordinate-residue versus deposited-polymer-sequence comparison passed with zero mismatches. [Coordinate audit](coordinate_sequence_audit.json)

Domain evidence remains **unresolved**: no authoritative complete residue-level assignment was found; partial assignments are retained without cross-virus number transfer. [Domain evidence](../../../config/gc_domain_assignments.json)

Historical contract/evidence digest drift and the hermetic-test and sidecar fixes are recorded in [provenance_reconciliation.json](../../orchestration/provenance_reconciliation.json).

### RFdiffusion provider dry run

- Status: `dry_run_local_valid`; live_submitted=false; account-scoped routes called=false.
- Local unnormalized baseline: task `Binder Design`, nonviral `insulin_target.pdb`, chain `A`, binderLength `70`, numDesigns `1`, verify `false`. [Dry run](provider_rfdiffusion/rfdiffusion_dry_run.json)
- Account normalization, sample/seed controls, runtime, output inventory, billing, and all live factor semantics remain unknown.

### Live RFdiffusion baseline

- Job `stage1-rfdiffusion-94e2fcedf9` reached **Complete** with 1 compute job, within the approved one-job cap.
- Observed queue time: **481 seconds**; runtime: **55 seconds**; returned artifacts: **6**. [Live record](provider_account/baseline_corrected/provider_live_baseline.json)
- The result archive contains a real RFdiffusion PDB, trajectory files, settings, and a finished-design log. [Results](provider_account/baseline_corrected/results.zip)
- `numDesigns>1`, `verify=true`, sample/seed semantics, and settled billing remain untested or unavailable.

## Provider preflight

- Execution mode: `observed_live_rfdiffusion_baseline`.
- Live job submitted: `true`.
- Terminal status: Complete.
- Provider compute jobs: 1; within the approved one-job cap.
- Observed queue time: 481 seconds.
- Observed runtime: 55 seconds.
- Returned artifacts: 6.
- Result validation: Archive and all six member digests pass; real PDB atoms and finished-design marker verified.
- Settled billing: unknown; weighted-hours data unavailable.

## Unresolved questions and evidence-freeze handoff

- Which conformation does the purified assay Gc adopt, given that neither deposited structure proves it?
- What is the assay glycan occupancy, as distinct from deposited glycan annotations?
- Organiser updates may indicate an N-terminal tag while the older brief says C-terminal; placement requires confirmation.
- What settled billing or weighted-hours change applies to the completed baseline?
- How are numDesigns greater than one and verify=true expanded into provider jobs, outputs, and billed units?
- Which supported settings control generation samples and seeds, and how are they counted?
- Which structural domain contains each decision residue and its same-chain contacts?
- Does the local site remain accessible and similarly shaped across the available Gc structures under a complete matched comparison?
- What atomic shape does the purified assay Gc adopt, and does the local geometry persist after A5 removal?
- What are the assay N280 glycan occupancy, glycan reach, and His-tag placement?
- Can an independent scientific reviewer examine the provisional site choice and the post-hoc hackathon policy change?

Publish the stored artifacts and these caveats and actual blockers at the evidence freeze. A completed reference audit or provider dry run must not be presented as a validated binding site, a measured provider price, or a binder result.
