import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.confounding import confounding


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 5: the matched pairs and the cross-stratification of each named confounder pair."""
    confounding(cfg)


if __name__ == "__main__":
    main()
