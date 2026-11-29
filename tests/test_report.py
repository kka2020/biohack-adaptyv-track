import tempfile
import unittest
from pathlib import Path

from stage1.manifest import record_snapshot, source_references, verify_sources
from stage1.report import generate_report
from stage1.util import Stage1Error, sha256_file, write_json


SOURCE = {"kind": "fasta", "url": "https://example.invalid/ref", "filename": "ref.fasta"}
RESPONSE = {"final_url": SOURCE["url"], "status": 200, "provenance_headers": {}}


class ReportTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        record_snapshot(self.root, "REF", SOURCE, b">ref\nACDE\n", RESPONSE)
        references = source_references(verify_sources(self.root, ["REF"]))
        self.audit_dir = self.root / "artifacts" / "stage1" / "audit-test"
        self.target = {
            "run_id": "audit-test",
            "status": "pass",
            "validation": {"status": "pass"},
            "source_references": references,
            "structures": [],
        }
        write_json(self.audit_dir / "target_audit.json", self.target)
        write_json(
            self.audit_dir / "site_evidence.json",
            {
                "run_id": "audit-test",
                "site_review": {"status": "open", "reason": "No scientific review."},
                "assay_claims": [],
                "claims": [],
            },
        )

    def tearDown(self):
        self.temporary.cleanup()

    def write_provisional_roadmap(self):
        orchestration = self.root / "artifacts" / "stage1" / "orchestration"
        orchestration.mkdir(parents=True)
        metrics_path = self.audit_dir / "structure_release" / "patch_metrics.json"
        metrics_path.parent.mkdir()
        write_json(
            metrics_path,
            {
                "patches": [
                    {
                        "pdb_id": "5LJY",
                        "patch_id": f"A5_contacts_{cutoff}",
                        "raw_coordinate_inventory": {"definition_residue_count": count},
                    }
                    for cutoff, count in (("4.0", 19), ("4.5", 24), ("5.0", 25))
                ]
            },
        )
        evaluation_path = self.audit_dir / "evaluation_final" / "target_5LJY_gc.pdb"
        evaluation_path.parent.mkdir()
        evaluation_path.write_bytes(b"provisional target bytes")
        contacts_path = self.audit_dir / "structure_release" / "a5_contacts.json"
        write_json(contacts_path, {"status": "recorded"})
        decision_path = orchestration / "site_decision_review_hackathon.json"
        target_path = self.audit_dir / "target_hackathon" / "target_config.json"
        target_path.parent.mkdir()
        decision = {
            "schema_version": 1,
            "patch_metrics": {
                "path": metrics_path.relative_to(self.root).as_posix(),
                "sha256": sha256_file(metrics_path),
            },
            "evaluation_target": {
                "path": evaluation_path.relative_to(self.root).as_posix(),
                "sha256": sha256_file(evaluation_path),
            },
            "provenance": {
                "a5_contacts": {
                    "path": contacts_path.relative_to(self.root).as_posix(),
                    "sha256": sha256_file(contacts_path),
                }
            },
            "site_outcomes": {
                "3D8": {"outcome": "unresolved"},
                "A5_3G1": {"outcome": "unresolved"},
            },
            "decision": {
                "primary": None,
                "secondary": "A5_3G1",
                "run_scope": "canary_only",
                "canary_authorized": True,
                "live_provider_authorized": False,
                "hotspots": [{}, {}, {}],
            },
            "evidence_status": "computed_provisional",
            "caveat_ledger": [
                "Domain assignments are incomplete.",
                "The alternate-structure comparison is incomplete.",
            ],
            "reviewer": {"name": "Provisional-use reviewer", "independent": False},
            "unresolved_questions": ["The assay conformation remains unknown."],
        }
        write_json(decision_path, decision)
        write_json(
            target_path,
            {
                "target_sha256": sha256_file(evaluation_path),
                "decision_sha256": sha256_file(decision_path),
                "metrics_provenance": {"sha256": sha256_file(metrics_path)},
                "generation_ready": True,
                "canary_authorized": True,
                "live_provider_authorized": False,
                "decision": {
                    "generation_authorized": True,
                    "generation_status": "provisional_canary_ready",
                    "large_generation_blocked": True,
                    "live_provider_authorized": False,
                },
            },
        )
        write_json(
            orchestration / "final_paths.json",
            {
                "site_decision": decision_path.relative_to(self.root).as_posix(),
                "patch_metrics": metrics_path.relative_to(self.root).as_posix(),
                "target_config": target_path.relative_to(self.root).as_posix(),
                "evaluation_target": evaluation_path.relative_to(self.root).as_posix(),
            },
        )

    def test_provisional_report_shows_usable_canary_and_caveats(self):
        self.write_provisional_roadmap()

        report, _ = generate_report(self.root, self.audit_dir)

        self.assertIn("Stage 1 status: **COMPLETE_PROVISIONAL**", report)
        self.assertIn("| Site review | **PROVISIONAL_USABLE** |", report)
        self.assertIn("| Hotspot selection | **PROVISIONAL_SET** |", report)
        self.assertIn("| Machine-readable target | **CANARY_INPUT_READY** |", report)
        self.assertIn("site_decision_review_hackathon.json", report)
        self.assertIn("Domain assignments are incomplete.", report)
        self.assertIn("The alternate-structure comparison is incomplete.", report)
        self.assertNotIn("VERIFIED, GENERATION BLOCKED", report)
        self.assertNotIn("Which binding site and 3-6 hotspots pass a separate scientific review?", report)

    def test_provider_integration_supersedes_historical_dry_run(self):
        self.write_provisional_roadmap()
        write_json(
            self.audit_dir / "provider_preflight.json",
            {
                "status": "dry_run",
                "execution_mode": "local_dry_run",
                "live_job_submitted": False,
                "summary": {},
                "questions": [],
            },
        )
        write_json(
            self.audit_dir / "provider_account" / "integration_summary.json",
            {
                "run_id": "audit-test",
                "status": "rejected",
                "execution_mode": "account_validation_and_rejected_baseline",
                "live_job_submitted": False,
                "summary": {"Live provider jobs": 0},
                "questions": [],
            },
        )

        report, _ = generate_report(self.root, self.audit_dir)

        self.assertIn("| Provider preflight | **REJECTED** | [integration_summary.json](provider_account/integration_summary.json) |", report)
        self.assertIn("Live job submitted: `false`", report)
        self.assertIn("Live provider jobs: 0", report)

    def test_live_baseline_renders_observed_metrics(self):
        self.write_provisional_roadmap()
        live_dir = self.audit_dir / "provider_account" / "baseline_corrected"
        live_dir.mkdir(parents=True)
        archive = live_dir / "results.zip"
        archive.write_bytes(b"verified test archive")
        write_json(
            live_dir / "provider_live_baseline.json",
            {
                "submission": {"stored_job_name": "nonviral-baseline-job"},
                "terminal_job": {"JobStatus": "Complete"},
                "timing": {"queue_seconds": 481, "runtime_seconds": 55},
                "counts": {"provider_compute_jobs": 1, "returned_artifacts": 6},
                "output_inventory": {
                    "archive_path": archive.relative_to(self.root).as_posix(),
                    "archive_sha256": sha256_file(archive),
                },
            },
        )

        report, _ = generate_report(self.root, self.audit_dir)

        self.assertIn("### Live RFdiffusion baseline", report)
        self.assertIn("nonviral-baseline-job", report)
        self.assertIn("Observed queue time: **481 seconds**", report)
        self.assertIn("runtime: **55 seconds**", report)
        self.assertIn("returned artifacts: **6**", report)

    def test_reference_pass_does_not_close_site_or_provider(self):
        write_json(
            self.audit_dir / "provider_preflight.json",
            {
                "status": "dry_run",
                "execution_mode": "local_dry_run",
                "live_job_submitted": False,
                "summary": {},
                "questions": [],
            },
        )

        report, path = generate_report(self.root, self.audit_dir)

        self.assertTrue(path.exists())
        self.assertIn("| Reference audit | **PASS** |", report)
        self.assertIn("| Site review | **OPEN** |", report)
        self.assertIn("| Provider preflight | **DRY_RUN** |", report)
        self.assertNotIn("Stage 1 passed", report)

    def test_digest_mismatch_halts_report(self):
        snapshot = self.root / self.target["source_references"]["REF"]["path"]
        snapshot.write_bytes(b">ref\nAAAA\n")

        with self.assertRaisesRegex(Stage1Error, "Digest mismatch"):
            generate_report(self.root, self.audit_dir)
        self.assertFalse((self.audit_dir / "stage1_decision.md").exists())


if __name__ == "__main__":
    unittest.main()
