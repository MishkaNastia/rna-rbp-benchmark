"""HydraRNA encoder of step 2, for the ``coral-hydra-rna`` environment (Python 3.9).

Loading, tokenization and encoding are those of ``scripts/hydrarna/verify_hydra_rna.py``
(``load_encoder``, ``tokenize``, ``encode``): ``<s>`` + one token per nucleotide (DNA letters)
+ ``</s>``, float16 on GPU, which HydraRNA's flash-attention needs. All windows have one
length, so a batch has no padding, which HydraRNA's convolution and scan would run over.

A few windows overflow in float16 (NaN or Inf states). As in
``scripts/encode_hydra_rna_context.py``, such a window is encoded again, alone, by a bfloat16
copy of the model; its row is listed in ``summary()``. A window not finite in bfloat16 either
stops the run.
"""

from __future__ import annotations

import copy
import platform
from pathlib import Path
from typing import Any

import numpy as np

from linear_probing.tokens import per_nucleotide_layout, pool


class HydraRNAEncoder:
    """Frozen HydraRNA: target and mean vectors of the final layer (1,024-d).

    Parameters
    ----------
    checkpoint : str
        ``HydraRNA_model.pt``.
    dictionary : str
        Folder of ``dict.txt``.
    device : str
    """

    name = "hydra_rna"
    alphabet = "DNA"

    def __init__(self, checkpoint: str, dictionary: str, device: str) -> None:
        import torch

        from scripts.hydrarna.verify_hydra_rna import load_encoder

        self.torch = torch
        self.checkpoint, self.dictionary, self.device = checkpoint, dictionary, device
        self.model, self.task, self.architecture = load_encoder(checkpoint, dictionary, device)
        self.wide = None  # the bfloat16 copy, made on the first overflow
        words = self.task.source_dictionary
        self.letter_ids = {letter: words.index(letter) for letter in "ACGT"}
        self.start_id, self.end_id = words.index("<s>"), words.eos()
        if any(i == words.unk() for i in self.letter_ids.values()):
            raise ValueError("a nucleotide letter is not in HydraRNA's dictionary")
        self.stats: dict[str, Any] = {"aligned_windows": 0, "bfloat16_fallback_rows": []}

    def encode(
        self, seqs: list[str], clip_indices: list[int], rows: list[int] | None = None
    ) -> tuple[np.ndarray, np.ndarray]:
        """Target and mean vectors of a batch (see :func:`linear_probing.embed.embed_sites`)."""
        from scripts.hydrarna.verify_hydra_rna import encode, tokenize

        torch = self.torch
        target, mask = per_nucleotide_layout(
            tokenize(self.task, seqs).numpy(),
            seqs,
            clip_indices,
            self.letter_ids,
            self.start_id,
            self.end_id,
        )
        states = encode(self.model, self.task, seqs, self.device)
        broken = (~torch.isfinite(states).flatten(1).all(1)).nonzero().flatten().tolist()
        for row in broken:
            if self.wide is None:
                self.wide = copy.deepcopy(self.model).to(torch.bfloat16)
            again = encode(self.wide, self.task, [seqs[row]], self.device)[0]
            if not torch.isfinite(again).all():
                raise ValueError(f"window {row} of the batch: NaN or Inf, also in bfloat16")
            with torch.inference_mode():
                states[row] = again.to(states.dtype)
        with torch.inference_mode():
            vectors = pool(states.float(), target, torch.as_tensor(mask, device=self.device))
        if rows is not None:
            self.stats["aligned_windows"] += len(seqs)
            self.stats["bfloat16_fallback_rows"] += [rows[row] for row in broken]
        return vectors[0].cpu().numpy(), vectors[1].cpu().numpy()

    def describe(self) -> dict[str, Any]:
        """Model, checkpoint, precision and library versions, for the manifest."""
        torch = self.torch
        dictionary = Path(self.dictionary) / "dict.txt"
        return {
            "model": self.name,
            "checkpoint": self.checkpoint,
            "checkpoint_bytes": Path(self.checkpoint).stat().st_size,
            "dictionary": str(dictionary),
            "architecture": {
                key: self.architecture.get(key)
                for key in ("arch", "n_layer", "encoder_embed_dim", "max_positions")
            },
            "dtype": "float16" if self.device != "cpu" else "float32",
            "device": self.device,
            "gpu": torch.cuda.get_device_name(0) if self.device.startswith("cuda") else None,
            "torch": torch.__version__,
            "python": platform.python_version(),
        }

    def summary(self) -> dict[str, Any]:
        """Aligned windows and the rows encoded in bfloat16."""
        return {
            "aligned_windows": self.stats["aligned_windows"],
            "bfloat16_fallback_rows": list(self.stats["bfloat16_fallback_rows"]),
        }
