"""Settings of the linear probing experiment (``conf/probing/config.yaml``).

Python 3.9-safe and free of Hydra/OmegaConf, so the HydraRNA environment can import it too.
"""

from __future__ import annotations

import os
from pathlib import Path
from string import Formatter
from typing import Any

import yaml

CONFIG_FILE = Path(__file__).resolve().parents[2] / "conf" / "probing" / "config.yaml"
ROOT_ENV = "RNA_BENCHMARK_ROOT"


def load_config(path: str | Path = CONFIG_FILE) -> dict[str, Any]:
    """Read the config and fill in the placeholders of its paths.

    Parameters
    ----------
    path : str or Path, default ``conf/probing/config.yaml``
        The YAML file.

    Returns
    -------
    dict
        The config. ``paths.root`` is ``$RNA_BENCHMARK_ROOT`` when that is set, else the
        file's value. Every value of ``paths`` has ``{user}`` (``$USER``, or ``unknown``) and
        any other key of ``paths`` filled in, in any order, so a path may be written in terms
        of another (``{root}``, ``{scratch}``, ``{hf_cache}``, ...).

    Raises
    ------
    KeyError
        If a path refers to a name that no other path defines.
    """
    with open(path, encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    paths = cfg["paths"]
    values = {"user": os.environ.get("USER", "unknown")}
    values["root"] = os.environ.get(ROOT_ENV, str(paths["root"]))
    unresolved = {key: str(value) for key, value in paths.items() if key != "root"}
    while unresolved:
        ready = [key for key, value in unresolved.items() if _names(value) <= values.keys()]
        if not ready:
            raise KeyError(f"paths cannot be resolved: {sorted(unresolved)}")
        for key in ready:
            values[key] = unresolved.pop(key).format(**values)
    cfg["paths"] = {key: values[key] for key in paths}
    return cfg


def _names(value: str) -> set[str]:
    """The placeholder names of a format string."""
    return {name for _, name, _, _ in Formatter().parse(value) if name}
