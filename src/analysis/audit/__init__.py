"""The research audit of the released results (``docs/RESEARCH_AUDIT.md``, ``results/audit/``).

The audit may cite only what the repository releases: the CSVs under ``figures/`` and the
tables under ``results/`` (:data:`src.analysis.audit.registry.SOURCES`). It reads nothing under
``paths.root``, runs no model and refits nothing, so it reproduces from a clone on a CPU.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: Stages, in the order they run. Each is a module with a ``run(cfg)`` function.
STAGES: tuple[str, ...] = ("claims", "check")


def run_stage(cfg: DictConfig) -> None:
    """Run ``audit.stage``.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/audit.yaml``.

    Raises
    ------
    ValueError
        If ``audit.stage`` is not ``all`` or one of :data:`STAGES`.
    """
    from importlib import import_module

    stage = cfg.audit.stage
    stages = STAGES if stage == "all" else (stage,)
    if any(s not in STAGES for s in stages):
        raise ValueError(f"audit.stage={stage!r}: choose all or one of {list(STAGES)}")
    for name in stages:
        import_module(f"src.analysis.audit.{name}").run(cfg)
