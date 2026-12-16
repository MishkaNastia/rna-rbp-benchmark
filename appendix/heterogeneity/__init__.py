from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: This appendix's own config folder (``heterogeneity.yaml``); the shared groups (``paths``,
#: ``data``) come from the main ``conf/`` on Hydra's search path.
CONF_DIR = Path(__file__).resolve().parent / "conf"

#: Stage (also the name of its function) to its module, in the order they run.
STAGES: dict[str, str] = {
    "experiment_metadata": "metadata",
    "site_aggregates": "aggregates",
    "master_table": "master_table",
    "rbp_level": "rbp_level",
    "confounding": "confounding",
    "embedding_distance": "embedding_distance",
    "contrasts": "contrasts",
    "hypotheses": "hypotheses",
    "confounding_prespecified": "confounding_prespecified",
    "figures": "figures",
}


def run_stage(cfg: DictConfig) -> None:
    """Run the stage named by ``heterogeneity.stage``.

    Only that stage's module is imported: ``embedding_distance`` runs in another environment
    than the rest.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``appendix/heterogeneity/conf/heterogeneity.yaml`` with ``heterogeneity.stage`` set.

    Raises
    ------
    ValueError
        If the stage is not one of :data:`STAGES`.
    """
    stage = cfg.heterogeneity.stage
    if stage not in STAGES:
        raise ValueError(f"heterogeneity.stage={stage!r}: choose one of {list(STAGES)}")
    getattr(import_module(f"appendix.heterogeneity.{STAGES[stage]}"), stage)(cfg)
