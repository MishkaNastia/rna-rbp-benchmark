"""Success and failure on matched pairs: stages 8 and 10 of the failure-mode analysis (P5).

Run from the repository root, in the pixi environment (``conf/failure_analysis.yaml``, block
``pairs``)::

    python scripts/failure_pairs.py pairs.step=rbps pairs.rbp_index=0   # one RBP
    python scripts/failure_pairs.py pairs.step=combine

The work is :func:`src.failure_analysis.pairs.pairs`; this script only adds Hydra (overrides,
run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.failure_analysis.pairs import pairs


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="failure_analysis")
def main(cfg: DictConfig) -> None:
    """Run ``pairs.step``."""
    pairs(cfg)


if __name__ == "__main__":
    main()
