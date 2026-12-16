#!/usr/bin/env python3
"""E1: can the model memorise 1,000 training windows with regularisation off?

This is a falsifiable sanity check on MuSIC 201, the model that scored 0.6809 AUROC on the
held-out set, and it is the first thing to run because every other diagnostic is noise if
it fails. The logic: a 13.5 M-parameter network given 1,000 examples, no dropout and enough
epochs *must* drive training AUROC to ~1.0. If it cannot, the ceiling is a bug in the
forward pass, the label wiring or the optimiser -- not a lack of data, width or depth.

Context that makes this worth running: the real run plateaus at train AUROC 0.714 against
val 0.686. A gap of 0.03 means the model is not overfitting, so it is either
capacity-limited or broken, and those two look identical from the training curve alone.
This separates them.

Design choices, and why:

* **No DataLoader, no h5 streaming during training.** The 1,000 windows are read once and
  kept on the GPU (1,000 x 201 x 1282 x 4 B = 1.03 GB). The question here is about
  optimisation, so the data path is removed from the experiment rather than trusted.
* **Dropout forced to 0** by patching ``F.dropout`` for the duration of this script and
  zeroing the attention module's own rate. ``model_code/model.py`` hardcodes 0.1 / 0.5 /
  0.3 / 0.3, so there is no flag to turn it off; patching here leaves the model code that
  real runs use untouched.
* **Several RBPs, balanced.** Windows are drawn from 10 RBPs, 50 positive and 50 negative
  each, so the protein branch and the cross-attention are actually exercised. A single-RBP
  subset could be memorised through the RNA branch alone and would prove less.

Usage:
    python overfit_check.py --data-root ... --rbp-list ... --embedding-dir ... [--epochs 300]
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import h5py
import numpy as np
import torch
import torch.nn.functional as F
from joint.data import h5_path
from joint.rbp_embeddings import RbpEmbeddings
from model_code.model import MuSIC
from torch import nn

LOG = logging.getLogger("overfit_check")


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--rbp-list", type=Path, required=True)
    ap.add_argument("--embedding-dir", type=Path, required=True)
    ap.add_argument("--n-rbps", type=int, default=10)
    ap.add_argument("--per-class", type=int, default=50, help="windows per class per RBP")
    ap.add_argument("--epochs", type=int, default=300)
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--learn-rate", type=float, default=1e-4)
    ap.add_argument("--species", default="HUMAN")
    ap.add_argument("--pretrain-rna-model", default="RiNALMo")
    ap.add_argument("--gpuid", type=int, default=0)
    ap.add_argument(
        "--keep-dropout",
        action="store_true",
        help="leave dropout at the model's hardcoded rates. The point of E1 is to remove "
        "regularisation, so this is only for comparing the two.",
    )
    ap.add_argument("--target-auc", type=float, default=0.99, help="success threshold")
    return ap.parse_args()


def load_subset(
    root: Path, rbps: list[str], index: dict[str, int], per_class: int, model: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read ``per_class`` positive and negative training windows for each of ``rbps``."""
    xs, ys, rs = [], [], []
    for rbp in rbps:
        for label, y in (("positive", 1.0), ("negative", 0.0)):
            path = h5_path(root, rbp, "train", label, model)
            with h5py.File(path, "r") as f:
                # Contiguous slice from the front: these files are one window per chunk, so
                # a slice is the cheapest read, and which windows we take is irrelevant to
                # whether the model can memorise them.
                xs.append(f["combined_features"][:per_class])
            ys.append(np.full(per_class, y, dtype=np.float32))
            rs.append(np.full(per_class, index[rbp], dtype=np.int64))
    return np.concatenate(xs), np.concatenate(ys), np.concatenate(rs)


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    device = f"cuda:{args.gpuid}" if torch.cuda.is_available() else "cpu"

    if not args.keep_dropout:
        # Patch rather than edit model_code/model.py, which real runs share.
        F.dropout = lambda x, *a, **k: x  # type: ignore[assignment]
        LOG.info("dropout disabled (F.dropout patched to identity)")

    all_rbps = [r.strip() for r in args.rbp_list.read_text().split() if r.strip()]
    rbps = all_rbps[: args.n_rbps]
    rbp_emb = RbpEmbeddings(args.embedding_dir, rbps, args.species).to(device)

    x, y, r = load_subset(
        args.data_root, rbps, rbp_emb.index, args.per_class, args.pretrain_rna_model
    )
    n = len(y)
    LOG.info(
        "%d windows over %d RBPs (%d positives), features %s, %.2f GB on device",
        n,
        len(rbps),
        int(y.sum()),
        x.shape[1:],
        x.astype(np.float32).nbytes / 1e9,
    )

    xt = torch.from_numpy(x).to(device).float()
    yt = torch.from_numpy(y).to(device)
    rt = torch.from_numpy(r).to(device)

    model = MuSIC(dim=rbp_emb.dim, n_heads=8).to(device)
    if not args.keep_dropout:
        # MultiheadAttention keeps its own rate, which F.dropout does not go through.
        model.interaction.cross_attention.dropout = 0.0
    n_params = sum(p.numel() for p in model.parameters())
    LOG.info(
        "model %.1f M parameters, lr %g, batch %d", n_params / 1e6, args.learn_rate, args.batch_size
    )

    opt = torch.optim.Adam(model.parameters(), lr=args.learn_rate)
    criterion = nn.BCEWithLogitsLoss()
    from sklearn.metrics import roc_auc_score

    best = 0.0
    for epoch in range(1, args.epochs + 1):
        model.train()
        perm = torch.randperm(n, device=device)
        tot = 0.0
        for i in range(0, n, args.batch_size):
            idx = perm[i : i + args.batch_size]
            rbp_repr, rbp_mask = rbp_emb.batch(rt[idx])
            logits = model(xt[idx], rbp_repr, rbp_mask).squeeze(1)
            loss = criterion(logits, yt[idx])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
            tot += float(loss) * len(idx)

        if epoch % 10 == 0 or epoch == 1:
            model.eval()
            with torch.no_grad():
                ps = []
                for i in range(0, n, 256):
                    sl = slice(i, i + 256)
                    rbp_repr, rbp_mask = rbp_emb.batch(rt[sl])
                    ps.append(torch.sigmoid(model(xt[sl], rbp_repr, rbp_mask).squeeze(1)))
                p = torch.cat(ps).float().cpu().numpy()
            auc = float(roc_auc_score(y.astype(int), p))
            best = max(best, auc)
            LOG.info("epoch %4d  train loss %.4f  train AUROC %.4f", epoch, tot / n, auc)
            if auc >= args.target_auc:
                LOG.info(
                    "PASS: memorised %d windows to AUROC %.4f at epoch %d -- the forward "
                    "pass, labels and optimiser are sound, so the 0.714 plateau on the full "
                    "set is a capacity or signal limit, not a bug.",
                    n,
                    auc,
                    epoch,
                )
                return

    LOG.error(
        "FAIL: best train AUROC %.4f over %d epochs on only %d windows with no dropout. A "
        "model this size must be able to memorise them, so something is wrong upstream of "
        "capacity -- check the label wiring, the protein batching and the forward pass "
        "before running any other experiment.",
        best,
        args.epochs,
        n,
    )
    raise SystemExit(1)


if __name__ == "__main__":
    main()
