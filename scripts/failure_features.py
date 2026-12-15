"""Class-specific errors by the site features of P3 and P4 (failure-mode analysis).

Run from the repository root, in the pixi environment (``conf/failure_analysis.yaml``, block
``features``)::

    python scripts/failure_features.py features.step=rbps features.rbp_index=0   # one RBP
    python scripts/failure_features.py features.step=combine

The work is :func:`src.failure_analysis.features.features`; this script only adds Hydra
(overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.failure_analysis.features import features


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="failure_analysis")
def main(cfg: DictConfig) -> None:
    """Run ``features.step``."""
    features(cfg)


if __name__ == "__main__":
    main()
