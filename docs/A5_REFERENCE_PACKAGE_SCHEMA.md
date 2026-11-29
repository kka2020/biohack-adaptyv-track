# A5 reference package schema

Created: 2026-11-29T06:55:13Z
Status: **Implementation schema with generated A5-reference and fixed-target control artifacts; no binding claim or generation authorization**

## 1. Purpose

Define a small, auditable package for A5-derived constructs and A5-geometry-guided candidate evaluation. The package should let another agent reproduce every geometric check without rerunning the A5 controls.

Use the strategy in [A5_GUIDED_EVALUATION_STRATEGY.md](A5_GUIDED_EVALUATION_STRATEGY.md).

## 2. Proposed layout

```text
artifacts/stage3/a5-reference/
  source_manifest.json
  a5_construct_candidates.json
  contact_map.json
  geometry_gates.json
  evaluation_metrics.schema.json
  integration_summary.json
```

Do not create a real `ranked.csv` from this package alone. `select_for_export` and `export_authorized` are separate decisions.

## 3. `source_manifest.json`

Record provenance before computing any derived metric.

| Field | Required content |
|---|---|
| `schema_version` | Integer schema version |
| `created_utc` | Package creation timestamp |
| `source_snapshot.path` | Digest-addressed 5LJY mmCIF snapshot |
| `source_snapshot.sha256` | Exact snapshot digest |
| `target.path` | Cleaned target used for generation and comparison |
| `target.sha256` | `fa02036018aab98515dccf313ce8476b2092621b999e6d0bc7fcbfdab0ab40e6` |
| `target.chain` | `A` |
| `target.evidence_status` | `computed_provisional` |
| `a5_complex.path` | Deposited A5–Gc reference structure |
| `a5_complex.sha256` | Exact reference-file digest |
| `residue_map.path` | Author/reference residue map used for all joins |
| `residue_map.sha256` | Exact residue-map digest |
| `contact_sources` | A5 contact map, patch metrics, pose review, and MSA review paths and digests |
| `source_unchanged` | Must be `true` after verification |

Do not upgrade `computed_provisional` analysis into experimental binding evidence. The deposited complex is the experimental structural reference; metrics computed from it are provisional analyses.

## 4. `a5_construct_candidates.json`

Use this file for A5-derived constructs only. Each record must distinguish exact deposited residues from removed residues.

| Field | Required content |
|---|---|
| `candidate_id` | Stable identifier such as `a5_tag_trim_v1` |
| `parent_construct` | Deposited A5 construct identifier |
| `sequence_segments` | Chain, role, author/reference boundaries, and exact sequence for each retained segment |
| `removed_segments` | Residue ranges and sequences explicitly removed, with reason |
| `sequence` | Final bare sequence after joining retained segments |
| `sequence_sha256` | SHA-256 of exact sequence bytes |
| `length` | Final residue count |
| `bare_single_chain` | Must be `true` |
| `standard_alphabet` | Must be `true` |
| `purification_tag_removed` | Removal verification, not inference from sequence alone |
| `variable_domain_sequence_preserved` | Exact-match evidence for retained variable domains |
| `expected_variable_residue_count` | 220 if all variable-domain residues are retained |
| `caveats` | Folding, expression, novelty, assay-conformation, and tag-placement limitations |

For the current reference partition, removing only the 39 purification-tag residues leaves 242 residues. Any additional deletion requires a separate structural rationale and digest change.

## 5. `contact_map.json`

Represent both deposited A5 contacts and tag-aware residue identity.

| Field | Required content |
|---|---|
| `gc_position` | Gc reference residue number |
| `uniprot_position` | UniProt reference position |
| `gc_author_seq_id` | Author residue identifier in the deposited structure |
| `gc_residue_name` | Expected residue identity |
| `a5_chain` | A5 chain, such as `H` or `L` |
| `a5_residue` | A5 author residue identifier |
| `a5_variable_domain` | `true` only for mapped variable-domain residues |
| `purification_or_cloning_tag` | `true` for tag-derived contacts |
| `deposited_distance_angstrom` | Measured distance in the deposited complex |
| `contact_cutoff_angstrom` | Cutoff used for the contact row |
| `source_path` | Source structure or contact artifact |
| `source_sha256` | Exact source digest |

Include the selected A5 patch positions 85, 86, 94, 95, 97, and 100, but retain the full reference contact map so candidates cannot be rejected merely for contacting a different part of the patch.

## 6. `geometry_gates.json`

Keep integrity stops separate from scientific heuristics.

### Integrity stops

- Wrong target, chain, site, residue identity, or selected hotspot without observed coordinates
- Missing or invalid source/output digests
- Untraceable, fabricated, mock, dry-run, or unresolved candidate evidence
- Empty, nonstandard-alphabet, multichain, tagged, duplicate, or over-length export sequence
- Provider-derived candidates without job authorization, identity, and cap compliance
- Any binder–target heavy-atom pair below 2.0 Å in a structure used for recommendation

### Provisional scientific checks

| Check | Rule |
|---|---|
| Selected hotspot geometry | Every selected hotspot must have a mapped distance; provisional maximum nearest distance is 8 Å |
| Direct hotspot contacts | At least two non-tag hotspot contacts within 5 Å |
| Contact-pair recovery | Report recovered deposited pairs at 4.0, 4.5, and 5.0 Å; do not treat a threshold as affinity |
| Target drift | Shared observed-core C-alpha RMSD is provisional evidence only |
| Binder fold | Binder-alone refold and RMSD are required for recommendation |
| Physical interface | Report clashes, packing, glycan obstruction, and tag-specific contacts separately |
| Developability | Charge, complexity, hydrophobicity, aggregation, expression, and tag risks are advisory unless explicitly gated |
| Independent interface | Required for recommendation; MSA-enabled Chai or separately reviewed alternative |
| Confirmation | Second model or second seed with intended epitope and no severe clash reproduced |

Missing metrics never pass. `hold_for_evidence` means required evidence is missing. `unvalidated_fallback` means real evidence exists but is weak. `submission_recommended` requires every declared gate.

## 7. `evaluation_metrics.schema.json`

Each normalized candidate record should contain:

```json
{
  "candidate_id": "string",
  "evidence_status": "real_observed or computed_provisional",
  "sequence": "bare standard-amino-acid sequence",
  "target": {
    "sha256": "target digest",
    "chain": "A",
    "site_id": "3D8 or A5_contacts_4.5_connected_exposed_6",
    "hotspots": [234, 235, 237],
    "hotspots_present_with_observed_coordinates": true
  },
  "provenance": {
    "run_id": "string",
    "source_path": "string",
    "input_sha256": "64 lowercase hex characters",
    "output_sha256": "64 lowercase hex characters"
  },
  "provider": {
    "used": true,
    "job_authorized": true,
    "within_spend_cap": true,
    "job_name": "string"
  },
  "work_completed": "plain-language description",
  "metrics": {
    "design_filters_pass": true,
    "design_ptm": 0.0,
    "filter_rmsd_angstrom": 0.0,
    "hotspots": [
      {
        "position": 234,
        "nearest_distance_angstrom": 0.0,
        "is_purification_or_cloning_tag": false
      }
    ],
    "target_core_ca_rmsd_angstrom": 0.0,
    "binder_fold": {"filter_rmsd_angstrom": 0.0},
    "developability": {},
    "independent_interface": {
      "ipSAE_interface": 0.0,
      "intended_hotspot_pairs_with_symmetric_pae_at_most_10_angstrom": 0,
      "intended_epitope_geometry_rechecked": true
    },
    "confirmation": {
      "second_model_or_second_seed": true,
      "intended_epitope_reproduced": true,
      "no_severe_clash": true
    },
    "binder_target_pairs_below_2_angstrom": 0
  },
  "unknowns": ["string"],
  "caveats": ["string"],
  "failed_checks": ["string"]
}
```

The A5-specific implementation must add:

- `target_aligned_pose_rmsd_angstrom`
- `deposited_contact_pairs_recovered` at 4.0, 4.5, and 5.0 Å
- `variable_domain_footprint_coverage`
- `tag_footprint_coverage`
- `tag_only_decoy_result`
- `target_core_ca_rmsd_angstrom`
- `binder_target_pairs_below_2_angstrom`

Do not replace direct target-aligned RMSD with a separate domain fit. A good separate-domain fit can hide a wrong overall pose.

## 8. Evaluation order

1. Verify archive and every member digest without unsafe extraction.
2. Confirm exact sequence and chain/residue mapping.
3. Compute target-core alignment and drift.
4. Compute direct target-aligned pose and deposited contact-pair recovery.
5. Separate variable-domain and tag contacts.
6. Check severe clashes and interface packing.
7. Check binder-alone fold and developability.
8. Add independent-interface and second-model/seed evidence only when authorized and available.
9. Apply frozen tiers and export caps without creating an automatic export.

For A5-derived variants, additionally compare retained variable domains and contact-forming loops directly with the deposited A5 structure.

## 9. Required caveat ledger

Every non-rejected candidate must record:

- What was actually done
- Evidence type
- Source input and output digests
- Unknowns
- Missing checks
- Failed checks
- Weak checks
- Interpretation limitations

Persistent limitations include A5 stabilisation, unknown assay conformation and glycan occupancy, provisional 3D8 evidence, computational counter-screens not being experimental negatives, and purified-Gc binding not proving viral neutralisation.

## 10. Acceptance checks for the A5 reference package itself

Before using the package for candidate evaluation, verify:

- Exact deposited A5 variable-domain sequence matches
- Exact Gc author/reference residue mapping
- Exact contact-map and source digests
- No tag contact is mislabeled as a variable-domain contact
- No direct RMSD is replaced by separate-domain RMSD
- Any tag-trimmed sequence differs from the deposited construct only by the declared removed segments
- Source bytes and historical policies remain unchanged
- No Chai/ipSAE confidence is presented as measured affinity or binding
- No real submission CSV or new provider job is inferred from package creation

## 11. Generated reference and control packages

The implemented A5 reference package is under `artifacts/stage3/a5-reference-reset/` and follows the layout above. The six selected hotspots now map to deposited parental A5 variable-domain contacts. The 242-residue tag-trimmed construct remains `hold_for_evidence`; parental contacts do not validate the edited sequence. The source manifest and contact map are digest-bound to the historical 5LJY evidence.

The future target for any separately reviewed canary is `artifacts/stage3/offline-reset/target_5LJY_gc_disulfide_aware.pdb`, SHA-256 `2201c133e74a86bd17785ad486c775381d1915d7a78297f77562bfa6b78043a0`. It preserves identical atom records and adds ten deposited `SSBOND` annotations. The reset 3D8 hotspot list is 245/246/247/248; the 234/235/237 examples elsewhere in this document are historical policy examples, not the reset choice.

The fixed-target control package adds:

```text
artifacts/stage3/fixed-target-preflight/
  request_draft.json
  control_residue_map.tsv
  boltz_schema.json
  validation.json
  preflight_package.json
  upload.json
  pre-upload/
  handoff.json
artifacts/stage3/fixed-target-correction-1/
  correction_package.json
  correction_package_redacted_digest.json
  revalidation.json
artifacts/stage3/fixed-target-correction-live/
  approval.json
  revalidation.json
  live_status.json
  handoff.json
  cases/boltz_a5_fixed_target_control/
    live_record.json
    results.zip
artifacts/stage3/fixed-target-review/
  fixed_target_control_review.json
  handoff.json
```

`control_residue_map.tsv` contains 616 rows: 374 observed Gc residues and 242 A5-construct residues, including all 220 variable-domain residues. Use it rather than assuming that sequential prediction positions equal deposited author numbering.

The completed control has request digest `b949e7d638b817acb1957837a2286d0e0b501936b43cf29021d1e03bb12ee021` and is `contact_rule_passed_full_pose_uncertified`: 5/6 selected hotspots contact A5 variable domains within 5 Å and 136 deposited pairs are recovered, but target RMSD is 19.88 Å, target-aligned A5 variable-domain RMSD is 27.75 Å, and interface RMSD is 16.61 Å. The archive also reports ipSAE_interface 0.253356 and ipTM 0.686389. These are computational diagnostics, not measured affinity or full-pose certification.

No generation or further provider job is authorized by these artifacts. The next acceptance review must address conformational divergence and full-pose criteria before any design preflight.
