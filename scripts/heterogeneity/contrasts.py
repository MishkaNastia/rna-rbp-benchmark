import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.contrasts import contrasts


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 8: tertile contrasts of every variable, and the embedding-distance associations."""
    contrasts(cfg)


if __name__ == "__main__":
    main()
