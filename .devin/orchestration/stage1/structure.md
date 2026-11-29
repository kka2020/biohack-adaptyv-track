You are the Stage 1 structure worker in a fresh Devin session. Work in /Users/kavin/projects/biohack-adaptyv.

Read .devin/orchestration/stage1/workstreams.json and ROADMAP.md lines 44-76 before acting. ROADMAP Stage 1 is the only requirements source. The existing target-preparation implementation and cached real inputs are complete; preserve them.

Your exclusive write paths are src/stage1/structure/ and tests/test_structure_*.py. Do not edit any other file. Do not choose a primary/secondary site, select hotspots, create a generation target, inspect credentials, submit provider jobs, or write shared reports/artifacts.

Implement a deterministic module runnable exactly as:
PYTHONPATH=src .venv/bin/python -m stage1.structure run --root . --audit-dir <audit-dir> --output-dir <output-dir>

It must use the verified cached 5LJY/5LJZ mmCIF snapshots and existing residue map/reference audit, work offline after cache population, and write a5_contacts.tsv, a5_contacts.json, patch_metrics.json and patch_comparison.tsv only under the caller's output-dir.

Requirements:
1. Compute Gc-A5 heavy-atom minimum-distance contacts at 4.0, 4.5 and 5.0 angstrom before any A5 removal. Identify Gc and A5 by deposited entity evidence, not guessed author numbering. Include archive and author chain/residue IDs, insertion code, Gc/UniProt positions where mapped, A5 partner IDs, distance, model/altloc policy and source SHA-256. Validate 4.0 contacts are a subset of 4.5, which are a subset of 5.0, and round-trip reported IDs to the source mmCIF.
2. Keep 3D8 full peptide, shorter i-strand and key residues distinct. Use A5 contact sets at each cutoff as related but separately reported patch definitions.
3. For both sites across both structures compute raw ordered/missing-coordinate inventories, solvent exposure with a declared method and parameters, local backbone geometry after local rather than whole-protein superposition, surface coherence using a declared residue-contact graph, deposited-glycan distance/exposure effects, and dependence on another domain or polymer chain.
4. Missing coordinates are null/missing, never zero exposure or evidence of burial. Do not infer assay conformation or glycan occupancy. Do not auto-reject a site for 5LJZ trimer-specific occlusion; emit conformation-dependent risk facts.
5. Do not invent domain boundaries or thresholds. If a required domain assignment or method contract is not sourceable, record it unknown and, if it blocks a roadmap metric, return NEEDS_ADVISOR with evidence.
6. Use Python 3.9, stdlib and existing Biopython/numpy only. Follow current code style and preserve existing comments. Write nonviral unit fixtures/tests for distances, altloc/model policy, missing coordinates, nested contacts and metric edge cases. Run only your owned tests with PYTHONPATH=src .venv/bin/python -m unittest discover -s tests -p 'test_structure_*.py' -v.

Return DONE with paths, exact tests and counts, a concise description of implemented metrics, and all limitations. Do not generate real artifacts yourself; the root will run your module after reviewing it. If you need a scope/contract decision, stop and return NEEDS_ADVISOR with decision ID, question, evidence, recommendation and blocked work.
