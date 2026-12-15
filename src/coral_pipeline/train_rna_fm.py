"""Train and evaluate the frozen RNA-FM CORAL variant on one fold of CORAL's own dataset.

This is misaac's ``scripts/misaac/coral/rna_fm_overlay/scripts/train_rna_fm.py`` moved into the
package (RNA-FM backbone only): the same seeds, batches, loss, optimizer, schedule, metrics and
checkpoint format, so runs can be compared with his.

Origin of the code below:

- ``pair_loss``, ``classification_metrics``: his ``pool_loss`` and ``metrics``, unchanged logic.
- ``run_epoch``: the body of his epoch loop.
- ``train_rna_fm``: the rest of his ``main``. Ours: the values come from ``cfg``; checkpoints go
  to ``paths.coral_rna_fm_checkpoint_dir`` and ``metrics.csv`` and ``arguments.txt`` to
  ``paths.coral_rna_fm_results_dir`` (his: one folder); no progress bar.
- ``load_fold_protein_states``: his check that every protein of the fold has saved states,
  plus ours: the file must hold unprojected states of the configured protein encoder, computed
  from the fold's protein sequences.
- ``evaluate_rna_fm``: ours. Scores the validation pairs with a saved checkpoint, as his
  validation phase does.

A training run cannot be resumed: as in the original, a checkpoint holds only the trainable
weights (``trainable_state_dict``) and the settings (``arguments``).
"""

from __future__ import annotations

import csv
import logging
import random
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
import torch
from omegaconf import OmegaConf
from sklearn.metrics import accuracy_score, f1_score, matthews_corrcoef
from torch.nn import functional
from torch.utils.data import DataLoader
from transformers import get_scheduler

from src.coral_pipeline.loading import add_coral_repo
from src.coral_pipeline.rna_fm import (
    ChunkCollator,
    RNAFMCoral,
    _sha256,
    build_rna_fm_coral,
    load_rna_fm,
    normalized_logsumexp_pool,
)

if TYPE_CHECKING:
    from collections.abc import Callable

    from omegaconf import DictConfig

log = logging.getLogger(__name__)

METRIC_COLUMNS = ("epoch", "phase", "loss", "accuracy", "f1", "mcc")


def load_fold_protein_states(
    path: str | Path, pairs: list[dict[str, Any]], protein_encoder: str, hidden_size: int
) -> dict[str, dict[str, Any]]:
    """Saved protein states of a fold, checked against the model and the fold's sequences.

    Parameters
    ----------
    path
        File written by misaac's ``cache_finetuned_protein_embeddings.py``:
        ``{"model": {...}, "embeddings": {Protein_id: {"last_hidden_state", ...}}}``.
    pairs
        Rows of the fold (``Protein_id``, ``Prot_seqs``) that will be scored.
    protein_encoder, hidden_size
        Protein encoder and state size the model expects.

    Returns
    -------
    dict
        The ``embeddings`` mapping.
    """
    payload = torch.load(path, map_location="cpu", weights_only=True)
    made_with = payload["model"]
    expected = {"protein_encoder": protein_encoder, "hidden_size": hidden_size, "unprojected": True}
    different = {key: made_with.get(key) for key, value in expected.items()
                 if made_with.get(key) != value}  # fmt: skip
    if different:
        raise ValueError(f"{path} was made with {different}, the model expects {expected}")
    entries = payload["embeddings"]
    sequences = {pair["Protein_id"]: pair["Prot_seqs"] for pair in pairs}
    missing = sorted(set(sequences) - set(entries))
    if missing:
        raise ValueError(f"{path} lacks {len(missing)} proteins of the fold, e.g. {missing[:3]}")
    changed = [protein for protein, sequence in sequences.items()
               if entries[protein]["sequence_sha256"] != _sha256(sequence)]  # fmt: skip
    if changed:
        raise ValueError(f"{path}: states of {len(changed)} proteins are of another sequence")
    return entries


def pair_loss(
    model: RNAFMCoral, batch: dict[str, Any], device: torch.device
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Loss of one batch of pairs: binary cross-entropy on the pooled window margins.

    Returns
    -------
    tuple
        The loss, the margin of each pair (class 1 minus class 0, pooled over its windows;
        positive means interaction) and the pair labels.
    """
    logits = model(
        {key: value.to(device) for key, value in batch["rna_batch"].items()},
        batch["protein_mask"].to(device),
        batch["protein_hidden_states"].to(device),
    )
    labels = batch["pair_labels"].to(device)
    margins = normalized_logsumexp_pool(
        logits[:, 1] - logits[:, 0], batch["chunk_to_pair"].to(device), labels.numel()
    )
    return functional.binary_cross_entropy_with_logits(margins, labels.float()), margins, labels


def classification_metrics(labels: list[int], margins: list[float]) -> dict[str, float]:
    """Accuracy, F1 and MCC of the predictions ``margin >= 0``."""
    predictions = [int(margin >= 0.0) for margin in margins]
    return {
        "accuracy": accuracy_score(labels, predictions),
        "f1": f1_score(labels, predictions, zero_division=0),
        "mcc": matthews_corrcoef(labels, predictions),
    }


def run_epoch(
    model: RNAFMCoral,
    loader: DataLoader,
    device: torch.device,
    optimizer: torch.optim.Optimizer | None = None,
    scheduler: Any = None,
    loss_fn: Callable[
        [RNAFMCoral, dict[str, Any], torch.device],
        tuple[torch.Tensor, torch.Tensor, torch.Tensor],
    ] = pair_loss,
) -> dict[str, float]:
    """One pass over ``loader``: a training pass if ``optimizer`` is given, else validation.

    Parameters
    ----------
    loss_fn
        How one batch becomes a loss, pair margins and pair labels. Defaults to this module's
        windowed :func:`pair_loss`; the full-length HydraRNA variant passes its own, so both
        share this loop (:mod:`src.coral_pipeline.train_hydra_rna`).

    Returns
    -------
    dict
        Mean batch ``loss`` and the :func:`classification_metrics` over all pairs.
    """
    training = optimizer is not None
    model.train(training)
    losses: list[float] = []
    labels: list[int] = []
    margins: list[float] = []
    for batch in loader:
        with (
            torch.set_grad_enabled(training),
            torch.autocast("cuda", dtype=torch.bfloat16, enabled=device.type == "cuda"),
        ):
            loss, pair_margins, pair_labels = loss_fn(model, batch, device)
        if training:
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
            scheduler.step()
        losses.append(loss.item())
        labels.extend(pair_labels.cpu().tolist())
        margins.extend(pair_margins.detach().cpu().tolist())
    return {"loss": float(np.mean(losses)), **classification_metrics(labels, margins)}


def _setup(
    cfg: DictConfig, splits: tuple[str, ...]
) -> tuple[RNAFMCoral, dict[str, DataLoader], torch.device]:
    """Seed, then build the model and one loader per split (the first one shuffled if train)."""
    torch.manual_seed(cfg.train.seed)
    np.random.seed(cfg.train.seed)
    random.seed(cfg.train.seed)
    torch.cuda.manual_seed_all(cfg.train.seed)
    device = torch.device(cfg.model.device)

    pairs = {
        split: pd.read_csv(Path(cfg.fold.dir) / f"{split}.csv").to_dict("records")
        for split in splits
    }
    empty = [split for split, rows in pairs.items() if not rows]
    if empty:
        raise ValueError(f"{cfg.fold.dir}: no pairs in {empty}")
    add_coral_repo(cfg.model.repo)
    rna_encoder = load_rna_fm(cfg.model.rna_fm, cfg.model.hidden_size, cfg.model.rna_fm_revision)
    if cfg.chunks.window_length > rna_encoder.max_rna_length:
        raise ValueError(
            f"window length {cfg.chunks.window_length} exceeds RNA-FM limit "
            f"{rna_encoder.max_rna_length}"
        )
    states = load_fold_protein_states(
        cfg.fold.protein_states,
        [pair for rows in pairs.values() for pair in rows],
        cfg.model.protein_encoder,
        cfg.model.protein_hidden_size,
    )
    collator = ChunkCollator(rna_encoder, states, cfg.chunks.window_length, cfg.chunks.stride)
    loaders = {
        split: DataLoader(
            rows,
            batch_size=cfg.train.parent_batch_size,
            shuffle=split == "train",
            collate_fn=collator,
            num_workers=cfg.train.num_workers,
        )
        for split, rows in pairs.items()
    }
    model = build_rna_fm_coral(
        rna_encoder,
        cfg.model.protein_hidden_size,
        cfg.model.hidden_size,
        cfg.model.num_cross_layers,
    ).to(device)
    return model, loaders, device


def _fold_dir(root: str | Path, cfg: DictConfig) -> Path:
    return Path(root) / cfg.fold.split / f"fold_{cfg.fold.number}"


def train_rna_fm(cfg: DictConfig) -> Path:
    """Train on the fold's ``train.csv``, validating on ``val.csv`` after every epoch.

    Writes ``epoch-<N>.pt`` to ``<paths.coral_rna_fm_checkpoint_dir>/<split>/fold_<n>/`` and
    ``metrics.csv`` (one row per epoch and phase) and ``arguments.txt`` to
    ``<paths.coral_rna_fm_results_dir>/<split>/fold_<n>/``.

    Parameters
    ----------
    cfg
        Config of the ``coral_rna_fm`` task (``conf/coral_rna_fm.yaml``).

    Returns
    -------
    Path
        The results folder.
    """
    if cfg.train.parent_batch_size < 1 or cfg.train.epochs < 1 or cfg.train.num_workers < 0:
        raise ValueError("batch size and epochs must be positive; num_workers must be non-negative")
    model, loaders, device = _setup(cfg, ("train", "val"))
    trainable = [parameter for parameter in model.parameters() if parameter.requires_grad]
    log.info("trainable parameters: %d", sum(parameter.numel() for parameter in trainable))
    steps = cfg.train.epochs * len(loaders["train"])
    optimizer = torch.optim.AdamW(trainable, lr=cfg.train.lr)
    scheduler = get_scheduler(
        "linear",
        optimizer=optimizer,
        num_warmup_steps=int(cfg.train.warmup_pct * steps),
        num_training_steps=steps,
    )

    arguments = {
        key: OmegaConf.to_container(cfg[key], resolve=True)
        for key in ("model", "fold", "chunks", "train")
    }
    result_dir = _fold_dir(cfg.paths.coral_rna_fm_results_dir, cfg)
    checkpoint_dir = _fold_dir(cfg.paths.coral_rna_fm_checkpoint_dir, cfg)
    for folder in (result_dir, checkpoint_dir):
        folder.mkdir(parents=True, exist_ok=True)
    (result_dir / "arguments.txt").write_text(OmegaConf.to_yaml(arguments), encoding="utf-8")
    with (result_dir / "metrics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=METRIC_COLUMNS)
        writer.writeheader()
        for epoch in range(1, cfg.train.epochs + 1):
            for phase, split in (("train", "train"), ("validation", "val")):
                training = phase == "train"
                row = run_epoch(
                    model,
                    loaders[split],
                    device,
                    optimizer if training else None,
                    scheduler if training else None,
                )
                writer.writerow({"epoch": epoch, "phase": phase, **row})
                handle.flush()
                log.info("epoch %d %s: %s", epoch, phase, row)
            state = {
                name: parameter.detach().cpu()
                for name, parameter in model.named_parameters()
                if parameter.requires_grad
            }
            torch.save(
                {"trainable_state_dict": state, "arguments": arguments},
                checkpoint_dir / f"epoch-{epoch}.pt",
            )
    return result_dir


def load_trainable_state(model: RNAFMCoral, checkpoint: str | Path) -> None:
    """Load a training checkpoint; it must hold exactly the model's trainable weights."""
    state = torch.load(checkpoint, map_location="cpu", weights_only=True)["trainable_state_dict"]
    trainable = {name for name, parameter in model.named_parameters() if parameter.requires_grad}
    if set(state) != trainable:
        raise ValueError(
            f"{checkpoint} does not hold the model's trainable weights: "
            f"{sorted(set(state) ^ trainable)[:5]}"
        )
    model.load_state_dict(state, strict=False)


def evaluate_rna_fm(cfg: DictConfig) -> dict[str, float]:
    """Score the fold's validation pairs with ``cfg.evaluate.checkpoint``.

    Parameters
    ----------
    cfg
        Config of the ``coral_rna_fm`` task.

    Returns
    -------
    dict
        ``loss``, ``accuracy``, ``f1`` and ``mcc``, as in a validation row of ``metrics.csv``.
    """
    model, loaders, device = _setup(cfg, ("val",))
    load_trainable_state(model, cfg.evaluate.checkpoint)
    row = run_epoch(model, loaders["val"], device)
    log.info("%s on %s/val.csv: %s", cfg.evaluate.checkpoint, cfg.fold.dir, row)
    return row
