"""Joint MuSIC training over many RBPs (dataset, loader, training loop, checkpoints).

The model itself is upstream MuSIC (github.com/GALE1228/MuSIC_pretrain, commit 69eaf9a,
MIT), vendored with two documented patches under ``external/music``. Importing this package
puts that folder on ``sys.path`` so that upstream's own absolute imports
(``model_code.model``, ``train_code.metrics_utils``) resolve unchanged.
"""

import sys
from pathlib import Path

UPSTREAM = Path(__file__).resolve().parents[2] / "external" / "music"
if str(UPSTREAM) not in sys.path:
    sys.path.insert(0, str(UPSTREAM))
