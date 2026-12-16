"""Load a task's Hydra config outside of ``@hydra.main`` (notebooks, interactive use)."""

from __future__ import annotations

from pathlib import Path

from omegaconf import DictConfig

CONF_DIR = Path(__file__).resolve().parents[1] / "conf"


def load_config(
    config_name: str | list[str] = "config",
    overrides: list[str] | None = None,
    config_dir: str | Path | None = None,
) -> DictConfig:
    """Compose the config of one task from ``conf/``, as its entry point sees it.

    Parameters
    ----------
    config_name : str
        Task config ``conf/<config_name>.yaml``, e.g. ``"prepare"`` (make the sequence sets,
        ``python scripts/prepare_sequences.py``).
    overrides : list of str, optional
        Hydra overrides, e.g. ``["data.rbp=AUH", "data.replicate=2"]``.
    config_dir : str or Path, optional
        Folder of the task config when it is not ``conf/``, e.g. an appendix's own ``conf/``
        (``appendix.failure_analysis.CONF_DIR``). ``conf/`` is then added to the search path, so
        the shared groups (``paths``, ``data``) still come from it.

    Returns
    -------
    DictConfig
        The composed config. ``cfg.paths.output_dir`` only resolves inside a Hydra run.
    """
    from hydra import compose, initialize_config_dir

    if isinstance(config_name, list):  # Original ProtT5 override-only interface
        overrides, config_name = config_name, "config"
    overrides = list(overrides or [])
    if config_dir is not None:
        overrides.append(f"hydra.searchpath=[file://{CONF_DIR}]")
    folder = Path(config_dir).resolve() if config_dir is not None else CONF_DIR
    with initialize_config_dir(version_base="1.3", config_dir=str(folder)):
        return compose(config_name=config_name, overrides=overrides)
