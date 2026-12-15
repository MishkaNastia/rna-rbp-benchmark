"""Failure-mode analysis of the CORAL variants on the eCLIP test sites (docs/FAILURE_ANALYSIS.md).

- ``unify``: stage 1, every run's scores on the same sites, joined by ``site_id`` and checked.

The package hashes the code files of P2's per-RBP results here, when it is first imported and
before any submodule is compiled: results are stamped with the code that was loaded, and an
edit made on disk during a run stamps the old hash (the run's results are then refused, the
safe direction).
"""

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
