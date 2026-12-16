"""The four paper figures and the CSVs behind them (``figures/README.md``)."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: Figure number -> (output stem, the function of each stage).
FIGURES: dict[int, str] = {
    1: "coral_validation",
    2: "linear_probing",
    3: "zero_shot_length",
    4: "sequence_context",
}

#: Stages. ``collect`` reads the saved results, ``plot`` only the CSVs, ``check`` compares the
#: two. ``all`` runs the first two: ``check`` is a verification step and is asked for by name.
STAGES: tuple[str, ...] = ("collect", "plot", "check")

#: What ``figures.stage=all`` runs.
DEFAULT_STAGES: tuple[str, ...] = ("collect", "plot")


def run_stage(cfg: DictConfig) -> None:
    """Run ``figures.stage`` for the figures in ``figures.only``.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/figures.yaml``.

    Raises
    ------
    ValueError
        If ``figures.stage`` is not ``all`` or one of :data:`STAGES`, or if ``figures.only``
        names a figure that does not exist.
    """
    from importlib import import_module

    stage = cfg.figures.stage
    stages = DEFAULT_STAGES if stage == "all" else (stage,)
    if any(s not in STAGES for s in stages):
        raise ValueError(f"figures.stage={stage!r}: choose all or one of {list(STAGES)}")

    only = list(cfg.figures.only) if cfg.figures.only is not None else list(FIGURES)
    unknown = [n for n in only if n not in FIGURES]
    if unknown:
        raise ValueError(f"figures.only={only}: no figure {unknown}; choose from {list(FIGURES)}")

    for s in stages:
        module = import_module(f"src.figures.{s}")
        for number in only:
            getattr(module, f"{s}_{FIGURES[number]}")(cfg)
