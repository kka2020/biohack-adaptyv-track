import tempfile
import unittest
from pathlib import Path

from stage1.structure.policy_evidence import evaluation_target_identity
from stage1.util import sha256_bytes, write_json


class EvaluationTargetContractTests(unittest.TestCase):
    def test_target_builder_sidecar_is_accepted(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            target = root / "target_5LJY_gc.pdb"
            target.write_bytes(b"test-target-bytes")
            write_json(
                root / "evaluation_target.json",
                {"target_file": target.name, "target_sha256": sha256_bytes(target.read_bytes())},
            )

            resolved, descriptor, digest = evaluation_target_identity(target, root)

            self.assertEqual(resolved, target)
            self.assertEqual(descriptor, str(root / "evaluation_target.json"))
            self.assertEqual(digest, sha256_bytes(b"test-target-bytes"))


if __name__ == "__main__":
    unittest.main()
