"""Stage 1 of the failure-mode analysis: every CORAL run's scores on the same eCLIP sites.

Run from the repository root, in the pixi environment (``conf/failure_analysis.yaml``)::

    python scripts/unify_predictions.py                                     # all, then combine
    python scripts/unify_predictions.py unify.step=rbps unify.rbp_index=0   # one RBP
    python scripts/unify_predictions.py unify.step=combine

The work is :func:`src.failure_analysis.unify.unify`; this script only adds Hydra (overrides,
run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.failure_analysis.unify import unify


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="failure_analysis")
def main(cfg: DictConfig) -> None:
    """Run ``unify(cfg)``."""
    unify(cfg)


if __name__ == "__main__":
    main()
