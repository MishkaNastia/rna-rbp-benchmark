"""P3 of the failure-mode analysis: similarity of the evaluation RBPs and RNAs to CORAL's training sets.

Run from the repository root, in the pixi environment with BLAST+ loaded
(``conf/failure_analysis.yaml``, block ``similarity``)::

    python scripts/failure_similarity.py similarity.step=prepare
    python scripts/failure_similarity.py similarity.step=search similarity.chunk_index=0
    python scripts/failure_similarity.py similarity.step=sites similarity.rbp_index=0
    python scripts/failure_similarity.py similarity.step=combine

The work is :func:`src.failure_analysis.similarity.similarity`; this script only adds Hydra
(overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.failure_analysis.similarity import similarity


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="failure_analysis")
def main(cfg: DictConfig) -> None:
    """Run ``similarity.step`` of the P3 analysis."""
    similarity(cfg)


if __name__ == "__main__":
    main()
