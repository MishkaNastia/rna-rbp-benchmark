import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.metadata import experiment_metadata


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 1 of the heterogeneity analysis: per-experiment dataset and assay metadata."""
    experiment_metadata(cfg)


if __name__ == "__main__":
    main()
