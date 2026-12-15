"""Settings of the linear probing experiment (``conf/probing/config.yaml``).

Python 3.9-safe and free of Hydra/OmegaConf, so the HydraRNA environment can import it too.
"""

from __future__ import annotations

import os
from pathlib import Path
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
        file's value; every value of ``paths`` has ``{root}``, ``{scratch}`` and ``{user}``
        (``$USER``, or ``unknown``) filled in.
    """
    with open(path, encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    paths = cfg["paths"]
    values = {"user": os.environ.get("USER", "unknown")}
    values["root"] = os.environ.get(ROOT_ENV, str(paths["root"]))
    values["scratch"] = str(paths["scratch"]).format(**values)
    resolved = {key: str(value).format(**values) for key, value in paths.items()}
    resolved["root"] = values["root"]
    cfg["paths"] = resolved
    return cfg
