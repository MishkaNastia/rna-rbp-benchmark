import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.embedding_distance import embedding_distance


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Pool both protein-state caches and summarise the distances."""
    embedding_distance(cfg)


if __name__ == "__main__":
    main()
