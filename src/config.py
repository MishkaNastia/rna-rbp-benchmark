"""Load the Hydra config outside of ``@hydra.main`` (notebooks, interactive use)."""

from __future__ import annotations

from pathlib import Path

from omegaconf import DictConfig

CONF_DIR = Path(__file__).resolve().parents[1] / "conf"


def load_config(overrides: list[str] | None = None, config_name: str = "config") -> DictConfig:
    """Compose the project config from ``conf/``, as ``scripts/`` entry points see it.

    Parameters
    ----------
    overrides : list of str, optional
        Hydra overrides, e.g. ``["data.rbp=AUH", "data.replicate=2"]``.
    config_name : str, default "config"
        Name of the primary config in ``conf/``.

    Returns
    -------
    DictConfig
        The composed config. ``cfg.paths.output_dir`` only resolves inside a Hydra run.
    """
    from hydra import compose, initialize_config_dir

    with initialize_config_dir(version_base="1.3", config_dir=str(CONF_DIR)):
        return compose(config_name=config_name, overrides=overrides or [])
