"""Run one stage of the heterogeneity analysis (appendix/heterogeneity/README.md)."""

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))

import hydra
from omegaconf import DictConfig

from appendix.heterogeneity import CONF_DIR, run_stage


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Run ``heterogeneity.stage``."""
    run_stage(cfg)


if __name__ == "__main__":
    main()
