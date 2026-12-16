"""Research audit of the released results (docs/RESEARCH_AUDIT.md, results/audit/)."""

import hydra
from omegaconf import DictConfig

from src.analysis.audit import run_stage
from src.config import CONF_DIR


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="audit")
def main(cfg: DictConfig) -> None:
    """Run ``audit.stage``."""
    run_stage(cfg)


if __name__ == "__main__":
    main()
