"""Training and evaluation for a joint MuSIC model, one forward pass per batch.

Upstream ``train_code/train_loop.py`` runs **two** forward passes per batch, one with the
source species' copy of the RBP and one with the target species' copy, then merges their
gradients with weights derived from how fast each loss is falling::

    output_sRBP = model(x, source_RBP_emb)
    output_tRBP = model(x, target_RBP_emb)
    ...
    p.grad = weight_cross_entropy_norm * g_cls + weight_smooth_norm * g_sm

That machinery exists for cross-species transfer: ``smooth_rate`` is the conservation
score between an RBP and its homolog in another species, and the second branch pulls the
model towards the homolog's soft labels. Within one species the README sets
``--smooth_rate 1``, which makes ``source_RBP == target_RBP``: both passes compute the
same thing, ``loss_total`` reduces to ``loss_cls``, and the gradient blend averages a
tensor with itself. So for a within-species joint model the second branch is pure cost.

Dropping it halves the compute per step and removes the ``retain_graph=True`` double
backward. The experiment here varies the RBP, not the species, so nothing is lost; if
cross-species smoothing is ever wanted back, use upstream's loop instead.

What replaces it: every sample carries its own RBP, so the protein embedding is gathered
per batch rather than held constant outside the loop.
"""

from __future__ import annotations

import logging

import numpy as np
import torch
from torch import nn
from torch.utils.data import DataLoader
from train_code.metrics_utils import MLMetrics

from .rbp_embeddings import RbpEmbeddings

LOG = logging.getLogger(__name__)

#: Gradient-norm clip, as upstream's ``clip_grad_norm_(model.parameters(), 5)``.
GRAD_CLIP = 5.0


def use_amp(device: str, amp_dtype: torch.dtype | None) -> bool:
    """Whether autocast will actually run.

    Both conditions matter and conflating them is a bug: ``amp_dtype`` may be set while
    the device is CPU, where this autocast does not apply. The inputs arrive as float16
    from the cache, so if autocast is not running they must be widened by hand or the
    first ``Linear`` fails with ``expected m1 and m2 to have the same dtype``. Checking
    only ``amp_dtype is None`` misses exactly the CPU case.
    """
    return amp_dtype is not None and device.startswith("cuda")


def _autocast(device: str, amp_dtype: torch.dtype | None):
    """Autocast context for ``device``, or a no-op when it does not apply."""
    if not use_amp(device, amp_dtype):
        return torch.autocast(device_type="cuda", enabled=False)
    return torch.autocast(device_type="cuda", dtype=amp_dtype)


def train_epoch(
    model: nn.Module,
    device: str,
    loader: DataLoader,
    rbp_emb: RbpEmbeddings,
    criterion: nn.Module,
    optimizer: torch.optim.Optimizer,
    amp_dtype: torch.dtype | None = torch.bfloat16,
) -> MLMetrics:
    """One training epoch over a loader that mixes RBPs.

    ``amp_dtype`` selects mixed precision; ``None`` trains in full float32. bfloat16 is
    the default because it has float32's exponent range, so unlike float16 it needs no
    loss scaling and cannot silently underflow a gradient, and because the inputs are
    already float16 on disk -- running the model in float32 would mean widening every
    window only to feed it through Tensor Cores that prefer the narrow type anyway.

    Metrics are accumulated **on the GPU** and moved across once, at the end of the epoch.
    Doing it per batch, as this previously did, meant three device-to-host copies and a
    ``loss.item()`` every step; each one blocks until the GPU drains, so at roughly 9,800
    steps per epoch the loop spent a large share of its time waiting on synchronisations
    that no one reads until the epoch is over.

    Returns
    -------
    MLMetrics
        Accumulated metrics, with the mean batch loss in ``other``.
    """
    amp = use_amp(device, amp_dtype)
    model.train()
    ys: list[torch.Tensor] = []
    ps: list[torch.Tensor] = []
    losses: list[torch.Tensor] = []
    n_skipped = 0

    for x0, y0, rbp_idx in loader:
        # A batch with one class gives BCE no gradient signal worth taking; upstream
        # skips these too (`if y0.sum() == 0 or y0.sum() == batch_size: continue`).
        # Tested on y0, which is still on the host: reading the sum of the GPU copy
        # would block until the device drained, which is the cost this loop is avoiding.
        pos = int(y0.sum())
        if pos == 0 or pos == y0.numel():
            continue

        x = x0.to(device, non_blocking=True)
        y = y0.to(device, non_blocking=True).float()
        if not amp:
            x = x.float()

        rbp_repr, rbp_mask = rbp_emb.batch(rbp_idx)

        optimizer.zero_grad(set_to_none=True)
        with _autocast(device, amp_dtype):
            logits = model(x, rbp_repr, rbp_mask).squeeze(1)
        loss = criterion(logits.float(), y)
        loss.backward()

        # Skip a batch whose gradients are not finite, instead of clipping them.
        # clip_grad_norm_ reduces to a single total norm, so one NaN or inf anywhere makes
        # that norm NaN, makes the clip coefficient NaN, and multiplies *every* parameter by
        # it: one pathological batch destroys the whole model, and the run then reports
        # "Input y_pred contains NaN" from the metrics an epoch later with no clue where it
        # came from. That is how jobs 25027127 (epoch 16) and 25027128 (epoch 32) died,
        # after the centre arm had already reached val AUROC 0.7570. Dropping the batch costs
        # one step out of ~9,800 an epoch; clipping it costs the run.
        total_norm = torch.nn.utils.clip_grad_norm_(model.parameters(), GRAD_CLIP)
        if not torch.isfinite(total_norm):
            n_skipped += 1
            optimizer.zero_grad(set_to_none=True)
            continue
        optimizer.step()

        with torch.no_grad():
            ys.append(y)
            ps.append(torch.sigmoid(logits.float()))
            losses.append(loss.detach())

    if n_skipped:
        # Loud, not silent: a few skips an epoch is the guard doing its job, but a count
        # that keeps climbing means the run is diverging and the guard is only hiding it.
        LOG.warning("skipped %d batches with non-finite gradients this epoch", n_skipped)

    met = MLMetrics(objective="binary")
    if ys:
        y_all = torch.cat(ys).cpu().numpy().astype(int)
        p_all = torch.cat(ps).cpu().numpy()
        mean_loss = float(torch.stack(losses).mean().cpu())
        met.update(y_all, p_all, [mean_loss])
    return met


@torch.no_grad()
def evaluate(
    model: nn.Module,
    device: str,
    loader: DataLoader,
    rbp_emb: RbpEmbeddings,
    criterion: nn.Module,
    amp_dtype: torch.dtype | None = torch.bfloat16,
) -> tuple[MLMetrics, np.ndarray, np.ndarray, np.ndarray]:
    """Score a loader that mixes RBPs.

    Uses the same precision as training by default. The metrics that come out of this
    decide early stopping and which epoch is kept, so the arrays are accumulated on the
    GPU and moved across once rather than per batch, for the same reason as in
    :func:`train_epoch`.

    Returns
    -------
    tuple
        Overall metrics, then the labels, probabilities and RBP indices of every sample,
        so per-RBP metrics can be computed afterwards without a second pass.
    """
    amp = use_amp(device, amp_dtype)
    model.eval()
    ys, ps, rs, losses = [], [], [], []

    for x0, y0, rbp_idx in loader:
        x = x0.to(device, non_blocking=True)
        y = y0.to(device, non_blocking=True).float()
        if not amp:
            x = x.float()
        rbp_repr, rbp_mask = rbp_emb.batch(rbp_idx)

        with _autocast(device, amp_dtype):
            logits = model(x, rbp_repr, rbp_mask).squeeze(1)
        logits = logits.float()
        losses.append(criterion(logits, y).detach())
        ys.append(y)
        ps.append(torch.sigmoid(logits))
        # To the device like the rest: keeping the loader's CPU tensor alive for the whole
        # sweep holds a reference into that batch's pinned buffer, so the pinned blocks
        # cannot be recycled and the host footprint grows with the number of batches. Over
        # 515,398 windows that was 74 GB of 90 and three OOM kills (jobs 24887443-45).
        rs.append(rbp_idx.to(device, non_blocking=True))

    y_all = torch.cat(ys).cpu().numpy()
    p_all = torch.cat(ps).cpu().numpy()
    r_all = torch.cat(rs).cpu().numpy()
    losses = [float(torch.stack(losses).mean().cpu())]
    met = MLMetrics(objective="binary")
    met.update(y_all.astype(int), p_all, [float(np.mean(losses))])
    return met, y_all, p_all, r_all


def per_rbp_metrics(
    y_all: np.ndarray, p_all: np.ndarray, r_all: np.ndarray, rbps: list[str]
) -> dict[str, dict[str, float]]:
    """AUROC, AUPRC and support per RBP, from :func:`evaluate`'s arrays.

    An RBP whose samples are all one class is reported with ``nan`` metrics rather than
    skipped, so the caller can see it happened.
    """
    from sklearn.metrics import average_precision_score, roc_auc_score

    out: dict[str, dict[str, float]] = {}
    for i, rbp in enumerate(rbps):
        m = r_all == i
        n = int(m.sum())
        if n == 0:
            continue
        y, p = y_all[m], p_all[m]
        single_class = len(np.unique(y)) < 2
        out[rbp] = {
            "n": n,
            "positives": int(y.sum()),
            "auroc": float("nan") if single_class else float(roc_auc_score(y, p)),
            "auprc": float("nan") if single_class else float(average_precision_score(y, p)),
        }
    return out
