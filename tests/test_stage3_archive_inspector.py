import hashlib
import tempfile
import unittest
import zipfile
from pathlib import Path

from stage3.archive_inspector import ArchiveInspectionError, inspect_archive


class ArchiveInspectorTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self):
        self.temporary.cleanup()

    def make_archive(self, members, name="result.zip"):
        path = self.root / name
        with zipfile.ZipFile(path, "w") as archive:
            for member_name, payload in members:
                archive.writestr(member_name, payload)
        return path

    def expected(self, path):
        with zipfile.ZipFile(path) as archive:
            return [{
                "name": item.filename,
                "bytes": item.file_size,
                "compressed_bytes": item.compress_size,
                "sha256": hashlib.sha256(archive.read(item)).hexdigest(),
            } for item in archive.infolist()]

    def test_verified_inventory_and_unclassified_layout(self):
        path = self.make_archive([
            ("model.pdb", b"ATOM\n"),
            ("scores.json", b"{}"),
            ("sequences.fa", b">A\nACDE\n"),
            ("run.log", b"log"),
            ("weights.npz", b"npz"),
            ("notes.txt", b"notes"),
            ("custom.data", b"custom"),
        ])
        result = inspect_archive(path, expected_members=self.expected(path))
        self.assertEqual(result["status"], "verified_with_unclassified_members")
        self.assertEqual(result["member_count"], 7)
        self.assertEqual(result["unclassified_members"], ["custom.data"])
        self.assertEqual(result["evidence_status"], "computed_provisional")
        self.assertEqual(result["inventory"]["structures_pdb"], ["model.pdb"])
        self.assertEqual(result["inventory"]["json"], ["scores.json"])
        self.assertEqual(result["inventory"]["sequences"], ["sequences.fa"])
        self.assertEqual(result["inventory"]["logs"], ["run.log"])
        self.assertEqual(result["inventory"]["numpy"], ["weights.npz"])
        self.assertEqual(result["inventory"]["text"], ["notes.txt"])
        self.assertFalse((self.root / "model.pdb").exists())

    def test_verified_without_unclassified_members(self):
        path = self.make_archive([("model.pdb", b"ATOM\n")])
        result = inspect_archive(path)
        self.assertEqual(result["status"], "verified")
        self.assertEqual(result["unclassified_members"], [])

    def test_archive_digest_mismatch_fails(self):
        path = self.make_archive([("model.pdb", b"ATOM\n")])
        with self.assertRaisesRegex(ArchiveInspectionError, "Archive digest mismatch"):
            inspect_archive(path, expected_archive_sha256="0" * 64)

    def test_member_digest_and_metadata_mismatch_fail(self):
        path = self.make_archive([("model.pdb", b"ATOM\n")])
        expected = self.expected(path)
        expected[0]["sha256"] = "0" * 64
        with self.assertRaisesRegex(ArchiveInspectionError, "Member metadata mismatch"):
            inspect_archive(path, expected_members=expected)
        expected = self.expected(path)
        expected[0]["bytes"] += 1
        with self.assertRaisesRegex(ArchiveInspectionError, "Member metadata mismatch"):
            inspect_archive(path, expected_members=expected)

    def test_missing_and_unexpected_members_fail(self):
        path = self.make_archive([("model.pdb", b"ATOM\n")])
        expected = self.expected(path) + [{"name": "missing.json", "sha256": "0" * 64}]
        with self.assertRaisesRegex(ArchiveInspectionError, "Missing archive members"):
            inspect_archive(path, expected_members=expected)
        with self.assertRaisesRegex(ArchiveInspectionError, "Unexpected archive member"):
            inspect_archive(path, expected_members=[])

    def test_unsafe_member_paths_fail(self):
        for name in ("../evil", "/absolute", "C:/evil", "C:\\evil", "./evil"):
            with self.subTest(name=name):
                path = self.make_archive([(name, b"bad")], name="unsafe.zip")
                with self.assertRaises(ArchiveInspectionError):
                    inspect_archive(path)

    def test_duplicate_and_case_insensitive_duplicate_paths_fail(self):
        path = self.make_archive([("same.txt", b"one"), ("same.txt", b"two")])
        with self.assertRaisesRegex(ArchiveInspectionError, "Duplicate archive member path"):
            inspect_archive(path)
        path = self.make_archive([("A.txt", b"one"), ("a.txt", b"two")], name="case.zip")
        with self.assertRaisesRegex(ArchiveInspectionError, "Duplicate archive member path"):
            inspect_archive(path)

    def test_member_and_total_size_limits_fail(self):
        path = self.make_archive([("big.txt", b"12345")])
        with self.assertRaisesRegex(ArchiveInspectionError, "exceeds size limit"):
            inspect_archive(path, max_member_bytes=4)
        with self.assertRaisesRegex(ArchiveInspectionError, "total uncompressed size limit"):
            inspect_archive(path, max_total_bytes=4)

    def test_invalid_zip_fails_cleanly(self):
        path = self.root / "broken.zip"
        path.write_bytes(b"not a zip")
        with self.assertRaises(ArchiveInspectionError):
            inspect_archive(path)


if __name__ == "__main__":
    unittest.main()
