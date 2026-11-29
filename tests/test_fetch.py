import tempfile
import unittest
from pathlib import Path

from stage1.fetch import fetch_sources
from stage1.manifest import verify_sources
from stage1.util import Stage1Error, write_json


class FetchTests(unittest.TestCase):
    def test_fetch_writes_verifiable_offline_cache(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            config = {
                "sources": {
                    "REF": {
                        "kind": "fasta",
                        "url": "https://example.invalid/ref",
                        "filename": "ref.fasta",
                    }
                }
            }
            config_path = root / "sources.json"
            write_json(config_path, config)

            def downloader(url):
                return b">ref\nACDE\n", {"final_url": url, "status": 200, "provenance_headers": {}}

            result = fetch_sources(root, config_path, downloader=downloader)
            verified = verify_sources(root, ["REF"])

            self.assertEqual(result["REF"]["sha256"], verified["REF"].sha256)
            self.assertEqual(verified["REF"].path.read_bytes(), b">ref\nACDE\n")

    def test_non_fasta_response_is_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            config_path = root / "sources.json"
            write_json(
                config_path,
                {"sources": {"REF": {"kind": "fasta", "url": "https://example.invalid", "filename": "ref.fasta"}}},
            )

            with self.assertRaisesRegex(Stage1Error, "not a FASTA"):
                fetch_sources(root, config_path, downloader=lambda url: (b"<html>", {}))


if __name__ == "__main__":
    unittest.main()
