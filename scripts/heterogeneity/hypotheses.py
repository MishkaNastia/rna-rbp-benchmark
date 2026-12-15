"""Stage 9: the confounder-adjusted associations, the master hypothesis table and the ranking.

Run from the repository root, in the pixi environment (``conf/heterogeneity.yaml``)::

    python scripts/heterogeneity/hypotheses.py

The work is :func:`src.heterogeneity.hypotheses.hypotheses`; this script only adds Hydra
(overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.hypotheses import hypotheses


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Adjust every association for its confounders and rank the hypotheses."""
    hypotheses(cfg)


if __name__ == "__main__":
    main()
