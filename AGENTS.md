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
- The proposed one-job MSA-enabled A5 control is blocked by the monthly provider quota with no job created and no submission attempts. Do not resubmit completed jobs or submit any provider job without quota, a valid normalized request, and separate explicit approval.
