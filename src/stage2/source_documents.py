import hashlib
import json
from pathlib import Path

from stage1.util import sha256_file


class RealIntegrationError(RuntimeError):
    pass


def _require(condition, message):
    if not condition:
        raise RealIntegrationError(message)


def _resolve(root, relative):
    path = Path(relative)
    if path.is_absolute() or ".." in path.parts:
        raise RealIntegrationError("Source paths must remain inside the project root")
    return root / path


class SourceDocuments:
    def __init__(self, root):
        self.root = Path(root)
        self.digests = {}

    def load(self, relative):
        path = _resolve(self.root, relative)
        payload = path.read_bytes()
        self.digests[Path(relative).as_posix()] = hashlib.sha256(payload).hexdigest()
        try:
            return json.loads(payload)
        except json.JSONDecodeError as error:
            raise RealIntegrationError("Invalid source JSON: " + str(relative)) from error

    def register_file(self, relative, expected_digest=None):
        path = _resolve(self.root, relative)
        actual = sha256_file(path)
        self.digests[Path(relative).as_posix()] = actual
        if expected_digest is not None:
            _require(actual == expected_digest, "Archive digest mismatch: " + str(relative))
        return actual

    def assert_unchanged(self):
        for relative, expected in self.digests.items():
            _require(sha256_file(_resolve(self.root, relative)) == expected, "Source changed during integration: " + relative)
