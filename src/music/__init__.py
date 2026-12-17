"""Joint MuSIC training over many RBPs.

The model is upstream MuSIC (github.com/GALE1228/MuSIC_pretrain, commit 69eaf9a, MIT),
vendored under ``external/music``, which importing this package puts on ``sys.path``.
"""

import sys
from pathlib import Path

UPSTREAM = Path(__file__).resolve().parents[2] / "external" / "music"
if str(UPSTREAM) not in sys.path:
    sys.path.insert(0, str(UPSTREAM))
