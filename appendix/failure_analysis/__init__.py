from __future__ import annotations

import hashlib
from collections.abc import Iterable
from importlib import import_module
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: This appendix's own config folder (``failure_analysis.yaml``); the shared groups (``paths``,
#: ``data``) come from the main ``conf/`` on Hydra's search path. Notebooks:
#: ``load_config("failure_analysis", config_dir=CONF_DIR)``.
CONF_DIR = Path(__file__).resolve().parent / "conf"

#: The stages with an entry point; each is a module and its function of the same name.
STAGES = ("unify", "baseline", "similarity", "site_features", "features", "pairs")

#: Files whose code decides P2's per-RBP results (``baseline.CODE_FILES``).
BASELINE_CODE_FILES = ("baseline.py", "metrics.py", "unify.py")


#: The package's former name and doc path, which the hash keeps: moving the package from ``src/``
#: to ``appendix/`` (2026-12-16) changed only its own name in the hashed files' imports and the
#: path of its README in two report strings, not their logic, so results stamped before the move
#: still match the code that wrote them.
_NAMES_HASHED_AS = (
    (b"appendix/failure_analysis/README.md", b"docs/FAILURE_ANALYSIS.md"),
    (b"appendix.failure_analysis", b"src.failure_analysis"),
    (b"appendix/failure_analysis", b"src/failure_analysis"),
)


def hash_code_files(names: Iterable[str]) -> str:
    """SHA-256 of the named files of this package as they are on disk now.

    The package's own name is hashed as its former one (:data:`_NAMES_HASHED_AS`), so the hash
    identifies the code, not where the package lives.
    """
    digest = hashlib.sha256()
    folder = Path(__file__).resolve().parent
    for name in names:
        data = (folder / name).read_bytes()
        for current, former in _NAMES_HASHED_AS:
            data = data.replace(current, former)
        digest.update(name.encode())
        digest.update(data)
    return digest.hexdigest()


#: :data:`BASELINE_CODE_FILES` hashed at package import.
BASELINE_CODE_HASH = hash_code_files(BASELINE_CODE_FILES)


def run_stage(cfg: DictConfig) -> None:
    """Run the stage named by ``stage`` (its ``<stage>.step`` says which part).

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``appendix/failure_analysis/conf/failure_analysis.yaml`` with ``stage`` set.

    Raises
    ------
    ValueError
        If the stage is not one of :data:`STAGES`.
    """
    if cfg.stage not in STAGES:
        raise ValueError(f"stage={cfg.stage!r}: choose one of {list(STAGES)}")
    getattr(import_module(f"appendix.failure_analysis.{cfg.stage}"), cfg.stage)(cfg)
