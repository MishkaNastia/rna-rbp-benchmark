"""Statistical analysis of the retained experiments (results/statistics/)."""

import hydra
from omegaconf import DictConfig

from src.analysis.statistics import run_stage
from src.config import CONF_DIR


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="statistics")
def main(cfg: DictConfig) -> None:
    """Run ``statistics.stage``."""
    run_stage(cfg)


if __name__ == "__main__":
    main()
