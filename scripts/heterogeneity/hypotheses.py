import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.hypotheses import hypotheses


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Adjust every association for its confounders and rank the hypotheses."""
    hypotheses(cfg)


if __name__ == "__main__":
    main()
