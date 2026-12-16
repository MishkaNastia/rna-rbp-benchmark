import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.figures import figures


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 6: the eight figures, as PNG (300 dpi) and PDF."""
    figures(cfg)


if __name__ == "__main__":
    main()
