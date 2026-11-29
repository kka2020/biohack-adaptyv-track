import unittest
from pathlib import Path

from stage1.util import read_json, sha256_file


ROOT = Path(__file__).resolve().parents[1]


class BoltzGenResultTests(unittest.TestCase):
    def test_all_twenty_real_candidates_have_verified_records_and_no_export(self):
        summary = read_json(ROOT / "artifacts/stage3/result-review/summary.json")
        records = read_json(ROOT / "artifacts/stage3/result-review/candidate_records.json")["candidates"]
        selection = read_json(ROOT / "artifacts/stage3/result-review/selection.json")
        self.assertEqual(summary["candidate_count"], 20)
        self.assertEqual(summary["provider_pass_filter_count"], 0)
        self.assertEqual(summary["tier_counts"], {"hold_for_evidence": 11, "rejected": 9})
        self.assertEqual(summary["independent_validation_ready_candidate_ids"], [])
        self.assertEqual(summary["submission_recommended_candidate_ids"], [])
        self.assertEqual(summary["export_candidate_count"], 0)
        self.assertFalse(summary["export_authorized"])
        self.assertFalse(selection["export_authorized"])
        self.assertEqual(len(records), 20)
        self.assertEqual(len({candidate["sequence"] for candidate in records}), 20)
        for candidate in records:
            self.assertNotIn("independent_interface", candidate["metrics"])
            self.assertNotIn("confirmation", candidate["metrics"])
            self.assertTrue(candidate["provider"]["job_authorized"])
            self.assertTrue(candidate["provider"]["within_spend_cap"])
            self.assertLessEqual(len(candidate["sequence"]), 250)
            self.assertNotIn(":", candidate["sequence"])
            self.assertEqual(candidate["provenance"]["output_sha256"], __import__("hashlib").sha256(candidate["sequence"].encode("ascii")).hexdigest())

    def test_reset_uses_computational_labels_and_liability_gates(self):
        records = read_json(ROOT / "artifacts/stage3/result-review-reset/candidate_records.json")["candidates"]
        results = read_json(ROOT / "artifacts/stage3/result-review-reset/evaluation.json")["results"]
        self.assertEqual(len(records), 20)
        self.assertTrue(all(candidate["evidence_status"] == "computed_provisional" for candidate in records))
        evaluated = {result["candidate_id"]: result for result in results}
        for candidate in records:
            result = evaluated[candidate["candidate_id"]]
            if result["tier"] == "rejected":
                continue
            self.assertIn("developability_liabilities", result["weak_checks"])
            self.assertFalse(result["submission_recommended"])

    def test_rejections_are_severe_clashes_and_archive_digests_resolve(self):
        results = read_json(ROOT / "artifacts/stage3/result-review/evaluation.json")["results"]
        rejected = [result for result in results if result["tier"] == "rejected"]
        self.assertEqual(len(rejected), 9)
        for result in rejected:
            self.assertEqual(result["hard_stops"], ["severe_clash"])
        for path in [
            "artifacts/stage3/result-review/candidate_records.json",
            "artifacts/stage3/result-review/evaluation.json",
            "artifacts/stage3/result-review/selection.json",
            "artifacts/stage3/result-review/summary.json",
        ]:
            self.assertTrue((ROOT / path).is_file())
            self.assertEqual(len(sha256_file(ROOT / path)), 64)


if __name__ == "__main__":
    unittest.main()
