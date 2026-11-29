You are the Stage 1 target builder in a fresh Devin session. Work in /Users/kavin/projects/biohack-adaptyv.

Read ROADMAP.md lines 56-65, .devin/orchestration/stage1/workstreams.json and config/site_decision_policy.json. Your exclusive write paths are src/stage1/target.py and tests/test_target.py. Do not edit any other file, change the site decision, select hotspots, inspect credentials or submit jobs.

Implement two deterministic commands:
PYTHONPATH=src .venv/bin/python -m stage1.target evaluation --root . --audit-dir <audit-dir> --output-dir <output-dir>
PYTHONPATH=src .venv/bin/python -m stage1.target final --root . --audit-dir <audit-dir> --evaluation-target <evaluation-target-pdb> --site-decision <path> --output-dir <output-dir>

Evaluation mode runs before site review. It must require the root's completed real a5_contacts.json before removing A5, build a cleaned 5LJY Gc target from the verified cached mmCIF, preserve archive/author numbering and insertion codes in the exported PDB, remove A5 and explicitly declared non-target records, record glycan treatment without inferring assay occupancy, and write target_5LJY_gc.pdb plus evaluation_target.json only under output-dir. Include source/target SHA-256, selected entity/chain, source snapshot provenance, cleaning operations and removed-record inventory. This evaluation target supplies the digest-recorded cleaned-target exposure context required by the frozen policy.

Final mode reuses the exact evaluation target and independent artifacts/stage1/orchestration/site_decision_review.json. Verify the evaluation target digest and policy/metrics/decision provenance; require the final target PDB to be byte-identical so metrics cannot be invalidated by rebuilding. Write target_5LJY_gc.pdb and target_config.json only under output-dir.

target_config.json must include source/target SHA-256, source snapshot provenance, selected chain/entity, primary/secondary decision or unresolved/canary/no-generation status, hotspots with full identifiers, exclusion constraints, glycan treatment, removed-record inventory, policy/metrics/decision digests and unresolved assay conformation, tag-placement and occupancy uncertainties.

Reparse the final target and prove every selected hotspot exists with observed coordinates and matching IDs. Fail if the decision requires hotspots that are absent/ambiguous, A5 remains, source or decision digests mismatch, or exported coordinates/IDs do not round-trip. Do not fabricate hotspots when no eligible set exists; represent no-generation/blocked status honestly. Add nonviral unit tests and run PYTHONPATH=src .venv/bin/python -m unittest tests.test_target -v. Do not generate real target artifacts yourself; the root will run both modes after real A5 contacts exist.

Return DONE with paths, tests and limitations, or NEEDS_ADVISOR with evidence if the evaluation/final contract cannot be satisfied.
