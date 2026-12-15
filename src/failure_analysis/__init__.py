"""Failure-mode analysis of the CORAL variants on the eCLIP test sites (docs/FAILURE_ANALYSIS.md).

Each stage has a per-RBP module and a ``*_combine`` module that pools its per-RBP results:

- ``unify``: stage 1, every run's scores on the same sites, joined by ``site_id`` and checked.
- ``baseline``: stage 2, per-RBP discrimination against the matched-negative baseline.
- ``similarity``, ``similarity_sites``: stage 3, train-test sequence and site similarity.
- ``site_features``, ``transcripts``, ``features``: stage 4, per-site covariates.
- ``pairs``, ``pair_models``, ``training``: stage 5, matched positive-negative pairs.
- ``metrics``: the shared estimators. ``figures``: the published panels.

The package hashes the code files of P2's per-RBP results here, when it is first imported and
before any submodule is compiled: results are stamped with the code that was loaded, and an
edit made on disk during a run stamps the old hash (the run's results are then refused, the
safe direction).

Only :data:`BASELINE_CODE_FILES` are hashed. ``features.py`` and ``pairs.py`` stamp this same
P2 fingerprint rather than their own bytes, so an edit to either leaves every saved stage-4 or
stage-5 folder looking valid; see docs/KNOWN_ISSUES.md before changing them.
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
