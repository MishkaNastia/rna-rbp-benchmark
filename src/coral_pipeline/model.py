"""Our subclasses of the original CORAL model classes.

Original file: ``<coral repo>/src/coral/model.py`` (commit 2ad656c8). The architecture, the
submodules and the weights are the original ones; nothing is copied. Each class below lists
what it changes compared with its parent, so the two files can be compared side by side.

This module imports ``coral``, so the CORAL repository must be importable first: call
``src.coral_pipeline.loading.add_coral_repo`` (``load_model`` does it for you).
"""

from coral.model import Coral as OriginalCoral
from coral.model import CoralConfig
from coral.model import CoralPretraining as OriginalCoralPretraining

__all__ = ["Coral", "CoralConfig", "CoralPretraining"]


class Coral(OriginalCoral):
    """CORAL backbone: RNA encoder, protein encoder, projection, cross encoder, pooler.

    Original: ``coral.model.Coral`` (model.py:538-584).

    Changes compared with the original: none yet.
    """


class CoralPretraining(OriginalCoralPretraining):
    """CORAL backbone plus the heads; the class the checkpoint is loaded into.

    Original: ``coral.model.CoralPretraining`` (model.py:587-696).

    Changes compared with the original:

    - ``__init__``: after the original constructor has built ``self.bert`` as an original
      ``Coral`` (model.py:607-608), its class is switched to our ``Coral``. Our subclass adds
      no parameters and no submodules, so the parameter names, and with them the checkpoint
      keys, stay exactly the same; only the methods looked up on ``self.bert`` change.
    """

    def __init__(self, config: CoralConfig) -> None:
        super().__init__(config)
        self.bert.__class__ = Coral
