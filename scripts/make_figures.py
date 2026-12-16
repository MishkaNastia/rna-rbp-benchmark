"""Build the four paper figures and the CSVs behind them (figures/README.md)."""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.figures import run_stage


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="figures")
def main(cfg: DictConfig) -> None:
    """Run ``figures.stage``."""
    run_stage(cfg)


if __name__ == "__main__":
    main()
