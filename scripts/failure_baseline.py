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
