from __future__ import annotations

import sys
from pathlib import Path


def add_coral_repo(repo: str | Path) -> None:
    """Make the original ``coral`` package importable from the given clone.

    Parameters
    ----------
    repo
        Root of the CORAL clone (``cfg.model.repo``); the package is in ``<repo>/src/coral``.
    """
    source = Path(repo) / "src"
    if not (source / "coral" / "model.py").is_file():
        raise FileNotFoundError(f"No CORAL package in {source}")
    if str(source) not in sys.path:
        sys.path.insert(0, str(source))
