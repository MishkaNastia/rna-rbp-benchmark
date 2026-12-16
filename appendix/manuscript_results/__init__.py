from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: This appendix's own config folder (``manuscript_results.yaml``); the shared groups
#: (``paths``, ``data``) come from the main ``conf/`` on Hydra's search path.
CONF_DIR = Path(__file__).resolve().parent / "conf"

#: Stage to its module, in the order they run. Each module has a ``run(cfg)`` function.
STAGES: dict[str, str] = {
    "dataset": "dataset",
    "coral_validation": "coral_validation",
}


def run_stage(cfg: DictConfig) -> None:
    """Run ``manuscript_results.stage``, or every stage in order.

    Only the stages asked for are imported, so a stage whose inputs are absent does not stop
    the others from running.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``appendix/manuscript_results/conf/manuscript_results.yaml``.

    Raises
    ------
    ValueError
        If ``manuscript_results.stage`` is not ``all`` or one of :data:`STAGES`.
    """
    stage = cfg.manuscript_results.stage
    stages = list(STAGES) if stage == "all" else [stage]
    if any(name not in STAGES for name in stages):
        raise ValueError(f"manuscript_results.stage={stage!r}: choose all or one of {list(STAGES)}")
    for name in stages:
        import_module(f"appendix.manuscript_results.{STAGES[name]}").run(cfg)
