# Stage 1 development

## Hackathon working rules

- Follow `.devin/rules/hackathon_constitution.md`: preserve usable provisional results with plain-language caveats, and do not treat missing optional validation as an automatic canary blocker.

## Environment

- Use the existing Python 3.9 environment in `.venv`.
- Runtime dependencies are pinned in `requirements.lock`; build and project metadata are in `pyproject.toml`.
- After editable installation, use `stage1`. Without installation, prefix commands with `PYTHONPATH=src .venv/bin/python -m stage1`.

## Verification

```bash
PYTHONPATH=src .venv/bin/python -m unittest discover -s tests -v
PYTHONPATH=src .venv/bin/python -m compileall -q src tests
.venv/bin/pip check
PYTHONPATH=src .venv/bin/python -m stage1 audit
```

The `audit`, `evidence`, and `report` steps work from the populated cache without network access. `fetch` accesses RCSB/UniProt, and `provider` accesses only the unauthenticated Tamarind catalog plus local mocks.

## Runs and safety

- `stage1 run` performs the audit, evidence mapping, public provider dry run, and report. Add `--fetch` to refresh public source snapshots.
- Source bytes are digest-addressed under `data/snapshots/`; current source metadata is in `data/manifest.json`.
- `artifacts/stage1/latest.json` points to the current artifact directory.
- Do not submit a live Tamarind job without explicit approval of the normalized request and a spend cap. Dry runs and mocks are not live observations.
- For hackathon canaries, use the successor policy and provisional-use review described in the hackathon constitution. Preserve historical frozen policies/reviews and record any scientific-independence limitation. Large generation remains outside Stage 1.

## Extended ROADMAP workflow

- Generate A5 contacts and patch metrics with `PYTHONPATH=src .venv/bin/python -m stage1.structure run --root . --audit-dir <audit-dir> --output-dir <output-dir> [--evaluation-target <path>]`.
- Build the evaluation target with `PYTHONPATH=src .venv/bin/python -m stage1.target evaluation --root . --audit-dir <audit-dir> --output-dir <output-dir>`.
- Build the final target with `PYTHONPATH=src .venv/bin/python -m stage1.target final --root . --audit-dir <audit-dir> --evaluation-target <evaluation-target-pdb> --site-decision <path> --output-dir <output-dir> [--policy <path>]`.
- Run the RFdiffusion public dry run with `PYTHONPATH=src .venv/bin/python -m stage1.provider.rfdiffusion_preflight --root . --audit-dir <audit-dir> --output-dir <output-dir>`.
- The current hackathon review preserves both scientific site outcomes as unresolved but marks Gc 234/235/237 as a provisional 3D8 canary set. The ready input is `target_hackathon/target_config.json`; this is not independent scientific certification, and large generation and live provider submission remain separately controlled.
- The corrected nonviral RFdiffusion baseline completed within its one-job cap: 481 seconds queued, 55 seconds running, and six returned artifacts with verified archive/member digests. No Gc canary has been submitted; multi-design, verification, sample/seed semantics, and settled billing remain unknown.

## Stage 2 pilot handoff

- Start with `artifacts/stage2/latest.json` and `artifacts/stage2/gc-canary-fa020360/handoff.json` for exact requests, job names, digests, timings, artifacts, caveats, and resume actions. Then read `artifacts/stage2/a5-confidence-review/handoff.json` and `artifacts/stage2/a5-pose-review/handoff.json` for the completed offline confidence and pose reviews.
- The reduced one-backbone pilot is complete with no candidates recommended for submission. The no-MSA Chai A5 control does not recover the deposited target/complex geometry; high PAE and zero ipSAE are consistent with failed pose recovery, not a scoring-parser discrepancy. Candidate ranking remains blocked, and no candidate should be submitted from the current evidence.
- The earlier proposed one-job MSA-enabled A5 control was initially quota-blocked with no job created and no submission attempts. The Stage 3 preflight below supersedes that quota status. Do not resubmit completed jobs or submit any provider job without a valid normalized request and separate explicit approval.

## Stage 3 bounded design direction

- Start with `artifacts/stage3/strategy_provenance.json`, then `artifacts/stage3/pilot-preflight/handoff.json` and `artifacts/stage3/pilot-preflight/pilot_package.json`. These record why the single-backbone/no-MSA loop was replaced, which alternatives were considered, and the digest-linked successor policy and requests.
- The current direction is a bounded two-site, two-modality BoltzGen funnel, not more sequences from the old backbone and not serial repetition of A5 controls. BindCraft is fallback only; large generation and expansion are not authorized.
- The frozen successor policy is `config/stage3_pilot_policy.json`. It separates format eligibility, scientific recommendation, and fallback export. Shortlist gates cover design quality, epitope contacts, clashes, target drift, binder fold, and developability. Final recommendation additionally requires independent interface evidence and a second model or seed. Null metrics never pass.
- `artifacts/stage3/pilot-preflight/target_sites.json` preserves the verified 3D8 234/235/237 set and the provisional A5 85/86/94/95/97/100 set. The six A5 residues were selected from the observed 4.5-angstrom contact map with CAR >= 0.2, fully modeled coordinates, connectivity, and no deposited glycan within 4.5 angstrom. A5-stabilisation and assay-conformation caveats remain.
- All five normalized requests validate with one requested provider job each and no existing job-name collision: four BoltzGen pilots plus one MSA-enabled A5 control. The package cap is five provider jobs, 20 raw designs, and eight final BoltzGen designs. Package normalized digest: `22fe549eda23ca378f3e47b20eb482d41e465137885c38afa5efc352344b5687`.
- Validation created no compute jobs. The package is `validated_pending_explicit_user_approval`, not submitted or approved for execution. No candidate prediction, retry, expansion, submission CSV, or live spend is authorized by the strategy, policy, validation, or documentation.

Rebuild the target-selection artifact:

```bash
PYTHONPATH=src .venv/bin/python -m stage3.pilot targets --root . --target-config artifacts/stage1/audit-e293c149206e3e48/target_hackathon/target_config.json --contacts artifacts/stage1/audit-e293c149206e3e48/structure_release/a5_contacts.json --policy config/stage3_pilot_policy.json --output artifacts/stage3/pilot-preflight/target_sites.json
```

Revalidate the five requests without submitting jobs:

```bash
PYTHONPATH=src .venv/bin/python -m stage3.pilot validate --root . --target-sites artifacts/stage3/pilot-preflight/target_sites.json --policy config/stage3_pilot_policy.json --msa-draft artifacts/stage2/a5-msa-control/request_draft.json --output-dir artifacts/stage3/pilot-preflight
```

## Stage 3 execution update

- The original five-request submission produced one live A5 Chai job. All four original BoltzGen requests were rejected before job creation because normalized `frameworkInputType: structure` is accepted by submit-job only with `scaffold: custom`. Those rejections are preserved under `artifacts/stage3/pilot-live/` and are not live model observations.
- A separate correction removing only `frameworkInputType` was validated and explicitly approved with new request digests. Its package is `artifacts/stage3/pilot-correction-1/correction_package.json`, normalized package digest `957cf5c63daa88c6f75fdf471941448fac9e705fafbf1c61d0486759a51ec288`.
- All four corrected BoltzGen jobs were submitted once and completed under `artifacts/stage3/correction-live/`. Together with the A5 control, there were five actual provider jobs, nine recorded submission attempts across the original and corrected packages, and zero automatic retries. The four pre-creation rejections created no provider jobs.
- Follow `artifacts/stage3/pilot-live/live_status.json` and `artifacts/stage3/correction-live/live_status.json`. No additional candidate prediction, retry, expansion, or submission CSV is authorized. Resume only existing job names and verify terminal artifacts before applying the frozen shortlist gates.
- The MSA-enabled A5 control is complete and digest-verified, but it failed known-pose recovery. Global confidence improved while ipSAE remained zero and no deposited A5 contact pair was recovered within 10 angstrom. The apparent 23/24 footprint is produced by purification tags; variable-domain coverage is 0/24. See `artifacts/stage3/a5-msa-review/a5_msa_review.json`. Do not use Chai as the sole finalist validator or run repeated Chai controls.
- All four corrected BoltzGen jobs completed with verified archives. All 20 returned designs were evaluated, not only the final two per run: 9 were rejected for severe clashes and 11 hold for evidence. None is ready for independent validation or submission. See `artifacts/stage3/result-review/summary.json`, `candidate_records.json`, and `evaluation.json`.
- BindCraft recovery required three separately approved normalized requests. The Bindome request was rejected before job creation because it requires a PyRosetta license. The first standard-BindCraft request was rejected before job creation because normalized custom-only fields are invalid with default filters. The complete default-filter correction was accepted as batch `stage3-gc-bindcraft-3d8-fa020360` (receipt label `stage3-gc-bindcraft-3d8-fa020360 batch`). The batch exposed 10 child jobs, so its cap discrepancy remains recorded. The user then cancelled the batch: `POST /stop-job` reported 11 stopped jobs, and the parent plus all 10 children are confirmed `Stopped`. The local resume process is also stopped. `cap_status` is now `cancelled_by_user`. Follow `artifacts/stage3/bindcraft-default-live/handoff.json`. Do not resume or resubmit the cancelled batch or start the new strategy without explicit approval.
- The authoritative session inventory is `artifacts/stage3/latest.json`. It points to an immutable timestamped manifest recording the Stage 2 analyses, Stage 3 strategy, targets, policy, normalized packages, approvals, rejections, live jobs, code, documentation, and verification results with SHA-256 digests.

## Offline scientific reset

- `artifacts/stage3/offline-reset/target_reset.json` is a separate provisional successor target review. It selects Gc 245/246/247/248 for the next 3D8 canary because all four have alanine-scanning support and pass the existing coordinate, exposure, connectivity, and deposited-glycan checks. It preserves the historical 234/235/237 decision and records C237's disulfide bond to C103. This is not an observed atomic 3D8 interface or generation authorization.
- `artifacts/stage3/offline-reset/target_5LJY_gc_disulfide_aware.pdb` has identical atom records to the historical 374-residue target plus ten deposited `SSBOND` records. Its SHA-256 is `2201c133e74a86bd17785ad486c775381d1915d7a78297f77562bfa6b78043a0`. `fixed_target_control_plan.json` is an unnormalized, unapproved fixed-target A5 control plan; no provider request or job was created.
- `artifacts/stage3/result-review-reset/` recomputes the historical BoltzGen review with `computed_provisional` evidence labels and enforced liability gates. The outcome remains 9 rejected, 11 hold, and no submission recommendation. `artifacts/stage3/a5-reference-reset/` maps the six selected hotspots to deposited parental A5 variable-domain contacts while keeping the tag-trimmed construct on hold.
- Rebuild these offline artifacts without provider work:

```bash
PYTHONPATH=src .venv/bin/python -m stage3.offline_reset --root . --output-dir artifacts/stage3/offline-reset
PYTHONPATH=src .venv/bin/python -m stage3.boltzgen_results --root . --live-root artifacts/stage3/correction-live --output-dir artifacts/stage3/result-review-reset --target-config artifacts/stage1/audit-e293c149206e3e48/target_hackathon/target_config.json --policy config/stage3_pilot_policy.json
PYTHONPATH=src .venv/bin/python -m stage3.a5_reference --root . --output-dir artifacts/stage3/a5-reference-reset
```

## Fixed-target A5 control preflight

- `config/stage3_fixed_target_control_policy.json` is the frozen control-only successor. It binds the disulfide-aware target and records the future A5 pose-recovery heuristic. It authorizes no generation, candidate prediction, upload, submission, or retry.
- `artifacts/stage3/fixed-target-preflight/` contains the 374-residue Gc plus 242-residue tag-trimmed A5 Boltz 2.2.1 draft and its explicit 616-row residue map. The template maps only Gc chain A; no A5 coordinates are supplied.
- The initial provider validation returned `file_not_uploaded`; that record is preserved under `artifacts/stage3/fixed-target-preflight/pre-upload/`. The user then approved upload only. The exact 261,769-byte target with SHA-256 `2201c133e74a86bd17785ad486c775381d1915d7a78297f77562bfa6b78043a0` was uploaded and registration was verified. The upload required two attempts because the first redirect request omitted the documented API-key forwarding and returned 401 without registering a file; the corrected request returned HTTP 200 and registration appeared on a later `/files` lookup without a third attempt. See `upload.json`.
- Revalidation passed with one requested provider job and no compute job created. The package was `validated_pending_explicit_user_approval` with normalized request digest `87ccd117240fc19ccb2461d350ccbd7e94710047cb2d6c57a6a6e2f08877d132` and package normalized digest `f40e8776f940918a70f7ff58b2ffdf968ee5f4a72f7bb31f0c67c34663156076`. The user subsequently approved one submission under the one-job/one-seed/one-sample/no-retry cap.
- The original approved submission was rejected before job creation because normalized `predictProteinAffinity: false` is accepted by submit-job only with `useBoltzServer: true`. See `artifacts/stage3/fixed-target-live/`. A separate correction removing only that field was approved and accepted once as `stage3-gc-boltz-a5-fixed-2201c133`: request digest `b949e7d638b817acb1957837a2286d0e0b501936b43cf29021d1e03bb12ee021`, package digest `2d6c18aba27a374aa767b39eead713848d0b8dd93382662d27504455ef9b27bb`. One provider job was created under the one-job/one-seed/one-sample/no-retry cap. Follow `artifacts/stage3/fixed-target-correction-live/live_status.json`; do not resubmit it. An earlier correction digest was incorrectly computed from the redacted account placeholder and was rejected by the pre-submission digest guard before any job; the incorrect package is preserved as `correction_package_redacted_digest.json`, and the raw-normalized revalidation is in `revalidation.json`.
- The accepted Boltz job completed in 217 seconds queued plus 76 seconds running. Its archive and all member digests are verified. The custom Gc template was processed and mapped to chain A. The offline review is `contact_rule_passed_full_pose_uncertified`: 5/6 A5 hotspots contact variable domains within 5 angstrom and 136 deposited contact pairs are recovered within their original cutoffs, but target RMSD is 19.88 angstrom, target-aligned A5 variable-domain RMSD is 27.75 angstrom, and A5 interface RMSD is 16.61 angstrom. There are zero interchain heavy-atom pairs below 2 angstrom. ipSAE_interface is 0.253356 and ipTM is 0.686389, but these are diagnostics, not proof of full-pose recovery or binding. See `artifacts/stage3/fixed-target-review/fixed_target_control_review.json`. No generation or further provider job is authorized by this result.
- Re-run validation without upload or submission:

```bash
PYTHONPATH=src .venv/bin/python -m stage3.fixed_target_control --root . --output-dir artifacts/stage3/fixed-target-preflight
```

Recompute the existing control review offline without a provider call:

```bash
PYTHONPATH=src .venv/bin/python -m stage3.fixed_target_control_review --root . --live-record artifacts/stage3/fixed-target-correction-live/cases/boltz_a5_fixed_target_control/live_record.json --output-dir artifacts/stage3/fixed-target-review
```
