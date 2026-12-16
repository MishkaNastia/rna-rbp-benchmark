import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.failure_analysis.site_features import site_features


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="failure_analysis")
def main(cfg: DictConfig) -> None:
    """Run ``site_features.step``."""
    site_features(cfg)


if __name__ == "__main__":
    main()
