from __future__ import annotations

import hashlib
from collections.abc import Iterable
from pathlib import Path

#: Files whose code decides P2's per-RBP results (``baseline.CODE_FILES``).
BASELINE_CODE_FILES = ("baseline.py", "metrics.py", "unify.py")


def hash_code_files(names: Iterable[str]) -> str:
    """SHA-256 of the named files of this package as they are on disk now."""
    digest = hashlib.sha256()
    folder = Path(__file__).resolve().parent
    for name in names:
        digest.update(name.encode())
        digest.update((folder / name).read_bytes())
    return digest.hexdigest()


#: :data:`BASELINE_CODE_FILES` hashed at package import.
BASELINE_CODE_HASH = hash_code_files(BASELINE_CODE_FILES)
