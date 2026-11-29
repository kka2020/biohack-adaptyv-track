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
- Account RFdiffusion validation passed, but two nonviral baseline submissions were rejected without creating a job. The corrected one-job baseline is approved but unsubmitted; observed runtime, outputs, fan-out, sample/seed semantics, and billing remain unknown.
