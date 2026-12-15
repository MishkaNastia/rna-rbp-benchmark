"""P4 per-site features of the failure-mode analysis (length and context, sequence, motifs, crosslinks).

Run from the repository root, in the pixi environment (``conf/failure_analysis.yaml``, block
``site_features``)::

    python scripts/failure_site_features.py site_features.step=prepare
    python scripts/failure_site_features.py site_features.step=rbps site_features.rbp_index=0

The work is :func:`src.failure_analysis.site_features.site_features`; this script only adds
Hydra (overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.failure_analysis.site_features import site_features


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="failure_analysis")
def main(cfg: DictConfig) -> None:
    """Run ``site_features.step``."""
    site_features(cfg)


if __name__ == "__main__":
    main()
