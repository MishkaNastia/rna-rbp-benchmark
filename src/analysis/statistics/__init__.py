"""Statistical analysis of the retained experiments (``results/statistics/``).

A downstream analysis: every stage reads tables or saved predictions that the model steps
wrote, refits nothing and runs no inference. :mod:`src.analysis.statistics.testing` holds the
tests, intervals and effect sizes; one module per stage holds the experiment's own design.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: Stages, in the order they run. Each is a module with a ``run(cfg)`` function.
STAGES: tuple[str, ...] = (
    "probing",
    "zero_shot",
    "context",
    "music",
    "variability",
)


def run_stage(cfg: DictConfig) -> None:
    """Run ``statistics.stage``.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/statistics.yaml``.

    Raises
    ------
    ValueError
        If ``statistics.stage`` is not ``all`` or one of :data:`STAGES`.
    """
    from importlib import import_module

    stage = cfg.statistics.stage
    stages = STAGES if stage == "all" else (stage,)
    if any(s not in STAGES for s in stages):
        raise ValueError(f"statistics.stage={stage!r}: choose all or one of {list(STAGES)}")
    for name in stages:
        import_module(f"src.analysis.statistics.{name}").run(cfg)
