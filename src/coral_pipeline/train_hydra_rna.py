"""Train and evaluate the full-length HydraRNA CORAL variant on one fold of CORAL's dataset.

the collaborator's protocol, value for value (``results/coral_rna_fm/.../arguments.txt``): 10 epochs, one
pair per optimizer step, AdamW at 1e-5, 5 % linear warm-up, bfloat16 autocast, seed 42, the
same fold. The only differences are the ones the model forces:

- there are no windows and no pooling, so the loss is binary cross-entropy on the margin of the
  pair itself (``logit 1 - logit 0``) instead of on a pooled margin;
- the RNA side reads saved HydraRNA states instead of running an encoder.

Reused from :mod:`src.coral_pipeline.train_rna_fm`: ``run_epoch`` (and through it
``classification_metrics``), ``load_fold_protein_states``, ``load_trainable_state`` and the
metrics columns. Only the batch
loss and the setup differ, so the two variants share their training loop.

A training run is resumable: besides the collaborator's per-epoch ``epoch-<N>.pt`` (trainable weights
only, his format, so the two runs stay comparable), a ``resume.pt`` holds the optimizer,
scheduler and epoch, which a requeued job picks up. ``resume.pt`` is not a result and is not
needed to evaluate a checkpoint.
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
from torch.nn import functional
from torch.utils.data import DataLoader
from transformers import get_scheduler

from src.coral_pipeline.hydra_rna import PairCollator, build_hydra_rna_coral, load_fold_rna_states
from src.coral_pipeline.loading import add_coral_repo
from src.coral_pipeline.train_rna_fm import (
    METRIC_COLUMNS,
    load_fold_protein_states,
    load_trainable_state,
    run_epoch,
)

if TYPE_CHECKING:
    from omegaconf import DictConfig

    from src.coral_pipeline.rna_fm import RNAFMCoral

log = logging.getLogger(__name__)

RESUME_NAME = "resume.pt"


def pair_loss(
    model: RNAFMCoral, batch: dict[str, Any], device: torch.device
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Loss of one batch of pairs: binary cross-entropy on the pair's own margin.

    The full-length counterpart of :func:`src.coral_pipeline.train_rna_fm.pair_loss`, without
    the window pooling: one row of the batch is one whole RNA, so its logits are the pair's.

    Returns
    -------
    tuple
        The loss, the margin of each pair (class 1 minus class 0; positive means interaction)
        and the pair labels.
    """
    logits = model(
        {key: value.to(device) for key, value in batch["rna_batch"].items()},
        batch["protein_mask"].to(device),
        batch["protein_hidden_states"].to(device),
    )
    labels = batch["pair_labels"].to(device)
    margins = logits[:, 1] - logits[:, 0]
    return functional.binary_cross_entropy_with_logits(margins, labels.float()), margins, labels


def _setup(
    cfg: DictConfig, splits: tuple[str, ...]
) -> tuple[RNAFMCoral, dict[str, DataLoader], torch.device]:
    """Seed, then build the model and one loader per split (train shuffled)."""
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
    everything = [pair for rows in pairs.values() for pair in rows]
    add_coral_repo(cfg.model.coral_repo)
    rna_states = load_fold_rna_states(
        cfg.rna.states,
        everything,
        cfg.model.checkpoint,
        cfg.model.rna_hidden_size,
        cfg.rna.use_special_tokens,
    )
    protein_states = load_fold_protein_states(
        cfg.fold.protein_states,
        everything,
        cfg.model.protein_encoder,
        cfg.model.protein_hidden_size,
    )
    collator = PairCollator(rna_states, protein_states)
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
    model = build_hydra_rna_coral(
        cfg.model.rna_hidden_size,
        cfg.model.protein_hidden_size,
        cfg.model.hidden_size,
        cfg.model.num_cross_layers,
    ).to(device)
    return model, loaders, device


def _fold_dir(root: str | Path, cfg: DictConfig) -> Path:
    return Path(root) / cfg.fold.split / f"fold_{cfg.fold.number}"


def _arguments(cfg: DictConfig) -> dict[str, Any]:
    return {
        key: OmegaConf.to_container(cfg[key], resolve=True)
        for key in ("model", "fold", "rna", "train")
    }


def train_hydra_rna(cfg: DictConfig) -> Path:
    """Train on the fold's ``train.csv``, validating on ``val.csv`` after every epoch.

    Writes ``epoch-<N>.pt`` and ``resume.pt`` to
    ``<paths.coral_hydra_rna_checkpoint_dir>/<split>/fold_<n>/``, and ``metrics.csv`` and
    ``arguments.txt`` to ``<paths.coral_hydra_rna_results_dir>/<split>/fold_<n>/``. An existing
    ``resume.pt`` is continued; finished epochs are kept and their metrics rows are preserved.

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna`` task.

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

    result_dir = _fold_dir(cfg.paths.coral_hydra_rna_results_dir, cfg)
    checkpoint_dir = _fold_dir(cfg.paths.coral_hydra_rna_checkpoint_dir, cfg)
    for folder in (result_dir, checkpoint_dir):
        folder.mkdir(parents=True, exist_ok=True)
    arguments = _arguments(cfg)
    (result_dir / "arguments.txt").write_text(OmegaConf.to_yaml(arguments), encoding="utf-8")

    first_epoch, rows = 1, []
    resume_path = checkpoint_dir / RESUME_NAME
    metrics_path = result_dir / "metrics.csv"
    if metrics_path.exists() and not resume_path.exists() and not cfg.train.overwrite:
        raise ValueError(
            f"{metrics_path} holds the results of a finished run and {resume_path} is gone: "
            "move them aside, or pass train.overwrite=true to replace them"
        )
    if resume_path.exists():  # a requeued or chained job continues instead of starting over
        saved = torch.load(resume_path, map_location=device, weights_only=False)
        model.load_state_dict(saved["model"], strict=False)
        optimizer.load_state_dict(saved["optimizer"])
        scheduler.load_state_dict(saved["scheduler"])
        first_epoch, rows = saved["epoch"] + 1, saved["rows"]
        log.info("resuming after epoch %d of %d", saved["epoch"], cfg.train.epochs)

    with metrics_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=METRIC_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
        handle.flush()
        for epoch in range(first_epoch, cfg.train.epochs + 1):
            for phase, split in (("train", "train"), ("validation", "val")):
                training = phase == "train"
                row = run_epoch(
                    model,
                    loaders[split],
                    device,
                    optimizer if training else None,
                    scheduler if training else None,
                    loss_fn=pair_loss,
                )
                rows.append({"epoch": epoch, "phase": phase, **row})
                writer.writerow(rows[-1])
                handle.flush()
                log.info("epoch %d %s: %s", epoch, phase, row)
            state = {
                name: parameter.detach().cpu()
                for name, parameter in model.named_parameters()
                if parameter.requires_grad
            }
            # the collaborator's format: the trainable weights and the settings, nothing else.
            torch.save(
                {"trainable_state_dict": state, "arguments": arguments},
                checkpoint_dir / f"epoch-{epoch}.pt",
            )
            torch.save(
                {
                    "model": state,
                    "optimizer": optimizer.state_dict(),
                    "scheduler": scheduler.state_dict(),
                    "epoch": epoch,
                    "rows": rows,
                },
                resume_path,
            )
    best = max((row for row in rows if row["phase"] == "validation"), key=lambda r: r["mcc"])
    log.info("best validation epoch %d: %s", best["epoch"], best)
    return result_dir


def evaluate_hydra_rna(cfg: DictConfig) -> dict[str, float]:
    """Score the fold's validation pairs with ``cfg.evaluate.checkpoint``.

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna`` task. With ``evaluate.checkpoint`` unset, the last
        ``epoch-<N>.pt`` of our own run is used.

    Returns
    -------
    dict
        ``loss``, ``accuracy``, ``f1`` and ``mcc``, as in a validation row of ``metrics.csv``.
    """
    model, loaders, device = _setup(cfg, ("val",))
    checkpoint = cfg.evaluate.checkpoint
    if not checkpoint:
        folder = _fold_dir(cfg.paths.coral_hydra_rna_checkpoint_dir, cfg)
        found = sorted(folder.glob("epoch-*.pt"), key=lambda p: int(p.stem.split("-")[1]))
        if not found:
            raise ValueError(f"{folder} holds no epoch-<N>.pt; set evaluate.checkpoint")
        checkpoint = found[-1]
    load_trainable_state(model, checkpoint)
    row = run_epoch(model, loaders["val"], device, loss_fn=pair_loss)
    log.info("%s on %s/val.csv: %s", checkpoint, cfg.fold.dir, row)
    return row


def probe_memory(cfg: DictConfig) -> list[dict[str, float]]:
    """Forward and backward on the fold's heaviest pairs, to size the training job.

    Takes the longest RNAs of the fold, each against the longest protein, runs a real training
    step and reports peak GPU memory and time. Uses random states of the right shape, so it
    needs no cache and can run before one exists.

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna`` task; ``probe.pairs`` RNAs are tried.

    Returns
    -------
    list of dict
        One row per pair: ``rna_tokens``, ``protein_tokens``, ``peak_gb``, ``seconds``.
    """
    torch.manual_seed(cfg.train.seed)
    device = torch.device(cfg.model.device)
    add_coral_repo(cfg.model.coral_repo)
    frame = pd.concat(
        [pd.read_csv(Path(cfg.fold.dir) / f"{split}.csv") for split in ("train", "val")]
    )
    lengths = sorted(frame.RNA_seqs.str.len().unique(), reverse=True)[: cfg.probe.pairs]
    protein_tokens = int(frame.Prot_seqs.str.len().max()) + 2
    special = 2 * int(cfg.rna.use_special_tokens)

    model = build_hydra_rna_coral(
        cfg.model.rna_hidden_size,
        cfg.model.protein_hidden_size,
        cfg.model.hidden_size,
        cfg.model.num_cross_layers,
    ).to(device)
    optimizer = torch.optim.AdamW(
        [p for p in model.parameters() if p.requires_grad], lr=cfg.train.lr
    )
    rows = []
    for length in lengths:
        rna_tokens = int(length) + special
        batch = {
            "rna_batch": {
                "hidden_states": torch.randn(1, rna_tokens, cfg.model.rna_hidden_size),
                "attention_mask": torch.ones(1, rna_tokens, dtype=torch.long),
            },
            "protein_mask": torch.ones(1, protein_tokens, dtype=torch.long),
            "protein_hidden_states": torch.randn(1, protein_tokens, cfg.model.protein_hidden_size),
            "pair_labels": torch.ones(1, dtype=torch.long),
        }
        if device.type == "cuda":
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats()
            torch.cuda.synchronize()
        start = torch.cuda.Event(enable_timing=True) if device.type == "cuda" else None
        end = torch.cuda.Event(enable_timing=True) if device.type == "cuda" else None
        if start:
            start.record()
        model.train()
        with torch.autocast("cuda", dtype=torch.bfloat16, enabled=device.type == "cuda"):
            loss, _, _ = pair_loss(model, batch, device)
        optimizer.zero_grad()
        loss.backward()
        optimizer.step()
        seconds = float("nan")
        peak = 0.0
        if start and end:
            end.record()
            torch.cuda.synchronize()
            seconds = start.elapsed_time(end) / 1e3
            peak = torch.cuda.max_memory_allocated() / 1e9
        rows.append(
            {
                "rna_tokens": rna_tokens,
                "protein_tokens": protein_tokens,
                "peak_gb": round(peak, 2),
                "seconds": round(seconds, 3),
            }
        )
        log.info("probe %s", rows[-1])
    return rows
