"""Stage 4: the three questions, and every variable tested against AUROC at RBP level.

Run from the repository root, in the pixi environment (``conf/heterogeneity.yaml``)::

    python scripts/heterogeneity/rbp_level.py

The work is :func:`src.heterogeneity.rbp_level.rbp_level`; this script only adds Hydra
(overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.rbp_level import rbp_level


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 4: the three questions, and every variable tested against AUROC at RBP level."""
    rbp_level(cfg)


if __name__ == "__main__":
    main()
