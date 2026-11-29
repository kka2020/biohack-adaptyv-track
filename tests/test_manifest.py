import tempfile
import unittest
from pathlib import Path

from stage1.manifest import load_manifest, record_snapshot, verify_sources
from stage1.util import Stage1Error


SOURCE = {"kind": "fasta", "url": "https://example.invalid/reference", "filename": "reference.fasta"}
RESPONSE = {"final_url": SOURCE["url"], "status": 200, "provenance_headers": {}, "revision_or_release": None}


class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self):
        self.temporary.cleanup()

    def test_changed_bytes_create_a_new_snapshot_without_replacing_old_bytes(self):
        first, changed_first = record_snapshot(self.root, "REF", SOURCE, b">ref\nACDE\n", RESPONSE)
        second, changed_second = record_snapshot(self.root, "REF", SOURCE, b">ref\nACDF\n", RESPONSE)

        self.assertTrue(changed_first)
        self.assertTrue(changed_second)
        self.assertNotEqual(first["sha256"], second["sha256"])
        self.assertEqual((self.root / first["path"]).read_bytes(), b">ref\nACDE\n")
        self.assertEqual((self.root / second["path"]).read_bytes(), b">ref\nACDF\n")
        self.assertEqual(len(load_manifest(self.root)["snapshots"]), 2)
        self.assertEqual(verify_sources(self.root)["REF"].sha256, second["sha256"])

    def test_identical_fetch_reuses_snapshot_and_records_retrieval(self):
        first, _ = record_snapshot(self.root, "REF", SOURCE, b">ref\nACDE\n", RESPONSE)
        second, changed = record_snapshot(self.root, "REF", SOURCE, b">ref\nACDE\n", RESPONSE)

        self.assertFalse(changed)
        self.assertEqual(first["sha256"], second["sha256"])
        self.assertEqual(len(load_manifest(self.root)["snapshots"]), 1)
        self.assertEqual(len(second["retrievals"]), 2)

    def test_digest_mismatch_halts_verification(self):
        snapshot, _ = record_snapshot(self.root, "REF", SOURCE, b">ref\nACDE\n", RESPONSE)
        (self.root / snapshot["path"]).write_bytes(b">ref\nAAAA\n")

        with self.assertRaisesRegex(Stage1Error, "Digest mismatch"):
            verify_sources(self.root)


if __name__ == "__main__":
    unittest.main()
