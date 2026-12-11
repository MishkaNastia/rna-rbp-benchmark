"""Load the original CORAL model and its trained weights into our subclasses.

Original: the loading lines of ``<coral repo>/scripts/predict.py`` (lines 52-67), which are not
a function there. ``load_model`` runs the same calls in the same order.
"""

from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from src.coral_pipeline.model import CoralPretraining

ADAPTER_FILE = "adapter_model.safetensors"


def add_coral_repo(repo: str | Path) -> None:
    """Make the original ``coral`` package importable from the given clone.

    Parameters
    ----------
    repo
        Root of the CORAL clone (``cfg.model.repo``); the package is in ``<repo>/src/coral``.
    """
    source = Path(repo) / "src"
    if not (source / "coral" / "model.py").is_file():
        raise FileNotFoundError(f"No CORAL package in {source}")
    if str(source) not in sys.path:
        sys.path.insert(0, str(source))


def load_model(
    repo: str | Path,
    checkpoint: str | Path,
    rna_encoder: str | Path,
    protein_encoder: str,
    device: str = "cpu",
) -> CoralPretraining:
    """Build CORAL, load the trained weights, merge the LoRA adapters and set eval mode.

    Parameters
    ----------
    repo
        Root of the CORAL clone.
    checkpoint
        Folder of the trained adapter (``adapter_config.json``, ``adapter_model.safetensors``).
    rna_encoder
        Folder of the DNABERT-2 base model.
    protein_encoder
        Hugging Face id or folder of the ESM-2 base model.
    device
        Device the merged model is moved to.

    Returns
    -------
    CoralPretraining
        Our subclass of the original class, with the LoRA weights merged in, in eval mode.
    """
    add_coral_repo(repo)
    from peft import PeftModel

    from src.coral_pipeline.model import CoralConfig, CoralPretraining

    # From here on: scripts/predict.py:55-65 of the original, with our subclass.
    config = CoralConfig(
        rna_encoder_checkpoint=str(rna_encoder),
        protein_encoder_checkpoint=str(protein_encoder),
    )
    base_model = CoralPretraining(config=config)
    peft_model = PeftModel.from_pretrained(base_model, str(checkpoint))
    merged_model = peft_model.merge_and_unload()
    merged_model.to(device).eval()
    return merged_model


def model_provenance(repo: str | Path, checkpoint: str | Path) -> dict[str, str]:
    """Identify the CORAL code and the trained weights that a run used.

    Parameters
    ----------
    repo
        Root of the CORAL clone (a git repository).
    checkpoint
        Folder of the trained adapter.

    Returns
    -------
    dict[str, str]
        ``coral_commit`` (git commit of the clone) and ``adapter_sha256`` (SHA-256 of
        ``adapter_model.safetensors``).
    """
    commit = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    digest = hashlib.sha256()
    with (Path(checkpoint) / ADAPTER_FILE).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return {"coral_commit": commit, "adapter_sha256": digest.hexdigest()}
