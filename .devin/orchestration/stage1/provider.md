You are the Stage 1 provider-engineering worker in a fresh Devin session. Work in /Users/kavin/projects/biohack-adaptyv.

Read .devin/orchestration/stage1/workstreams.json, ROADMAP.md lines 67-76, the installed Tamarind skill and existing provider code/tests. Preserve working behavior and comments.

Your exclusive write paths are src/stage1/provider/, tests/test_provider_*.py and config/provider_experiments.json. Do not edit config/provider_baseline.json or any shared file. Never inspect/read/print credentials, call account-scoped endpoints, upload the Hantaan target, submit/rerun/stop/delete a live job, or claim observed runtime/output/billing. Public documentation/catalog requests and local mocks are allowed.

The existing ESMFold example cannot answer RFdiffusion semantics. Implement an RFdiffusion-specific, provider-supported nonviral dry-run baseline and a one-factor-at-a-time experiment contract for numDesigns, verify, samples and seeds. Use a provider-documented nonviral example if available. If a complete valid RFdiffusion baseline cannot be established from public inputs, still implement the experiment contract and clearly mark the unresolved input; return NEEDS_ADVISOR rather than inventing a payload or using the viral target.

Implement a module runnable exactly as:
PYTHONPATH=src .venv/bin/python -m stage1.provider.rfdiffusion_preflight --root . --audit-dir <audit-dir> --output-dir <output-dir>

It must write rfdiffusion_dry_run.json only under output-dir, distinguish observed public documentation, documented provider contracts, local/mock validation and unknown account/live behavior, and include the proposed normalized-or-local request, request digest, provenance, smallest supported design/sample/seed settings and explicit live_submitted false. Do not call /validate-job or any authenticated route in this worker.

config/provider_experiments.json must define the baseline and independent variants with one changed factor at a time, unknown untested combinations, total-spend-cap approval placeholder and reconciliation requirements. Requests, provider jobs, returned artifacts and billed units must remain separate counts. No live failure induction.

Add/adjust mocks for public schema shapes, normalized settings, timeout/5xx reconciliation, pagination, terminal states, result redaction and approval/cap enforcement as appropriate. Run only owned tests with PYTHONPATH=src .venv/bin/python -m unittest discover -s tests -p 'test_provider_*.py' -v.

Return DONE with paths, tests, proposed baseline/variant status and limitations. Do not generate real provider artifacts yourself; the root will run the dry-run module. If scope or input clarification is required, return NEEDS_ADVISOR with decision ID, question, evidence, recommendation and blocked work.
