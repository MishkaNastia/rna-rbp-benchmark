import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.master_table import master_table


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 3: performance, protein, RNA and assay characteristics in one experiment table."""
    master_table(cfg)


if __name__ == "__main__":
    main()
