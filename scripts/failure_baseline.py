"""P2 of the failure-mode analysis: baseline metrics, within-cell concordance, class-specific errors.

Run from the repository root, in the pixi environment (``conf/failure_analysis.yaml``)::

    python scripts/failure_baseline.py                                        # all, then combine
    python scripts/failure_baseline.py baseline.step=rbps baseline.rbp_index=0   # one RBP
    python scripts/failure_baseline.py baseline.step=combine

The work is :func:`src.failure_analysis.baseline.baseline`; this script only adds Hydra
(overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.failure_analysis.baseline import baseline


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="failure_analysis")
def main(cfg: DictConfig) -> None:
    """Run ``baseline.step`` of the P2 analysis."""
    baseline(cfg)


if __name__ == "__main__":
    main()
