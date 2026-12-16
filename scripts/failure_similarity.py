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
