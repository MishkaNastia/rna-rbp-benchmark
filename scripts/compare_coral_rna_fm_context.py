import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.coral_pipeline.rna_fm_context_compare import compare_context


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_rna_fm_context")
def main(cfg: DictConfig) -> None:
    """Run ``compare_context(cfg)``."""
    compare_context(cfg)


if __name__ == "__main__":
    main()
