"""Train one MuSIC model jointly over several RBPs.

Upstream ``main.py --train`` trains a model for a single ``--rbp_name``. This entry point
trains one model over a list of RBPs, so the protein embedding becomes an input that
varies per sample instead of a constant baked into the run. That is what makes it
possible to ask whether representing RBP identity helps, and to score an RBP the model
never saw.

The model architecture is unchanged: ``MuSIC.forward`` already accepted ``rbp_repr`` as
``[B, Lp, D]``. Only the plumbing around it changed, plus a padding mask on the
cross-attention. See ``src/music/rbp_embeddings.py``, ``src/music/data.py`` and
``src/music/train_loop.py`` for what each part replaces and why.

RNA embeddings are **not** generated here. Run MuSIC's own embedding step per RBP first,
which writes ``<RBP>/<label>_data/<split>_RiNALMo_rnaembedding.h5`` next to the FASTA;
this script only reads that cache.

Example
-------
::

    python scripts/music/train.py \
        --data-root    .../music_data/within_species \
        --rbp-list     conf/music/rbps.txt \
        --embedding-dir "$RNA_BENCHMARK_ROOT/protein_embedding_prott5/prot_t5_xl_uniref50/embeddings" \
        --out-dir      "$RNA_BENCHMARK_ROOT/retrained/music/centre_5k" \
        --batch-size 64 --num-epochs 200 --gpuid 0
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path

import torch
from torch import nn

# isort: off
# importing src.music puts the vendored upstream (external/music) on sys.path,
# so it must come before the model_code imports.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import src.music  # noqa: F401
from model_code.GradualWarmupScheduler import GradualWarmupScheduler
from model_code.model import MuSIC
from src.music.checkpoint import (
    fingerprint,
    load_checkpoint,
    rng_state,
    save_checkpoint,
    set_rng_state,
)
from src.music.data import (
    BUFFER_BLOCKS,
    load_split,
    load_split_blocks,
    make_block_loader,
    make_loader,
)
from src.music.rbp_embeddings import RbpEmbeddings
from src.music.train_loop import evaluate, per_rbp_metrics, train_epoch
# isort: on

LOG = logging.getLogger("music.train")


def parse_args() -> argparse.Namespace:
    """Command-line arguments, defaults matching upstream ``main.py`` where they overlap."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--data-root", type=Path, required=True, help="dir of <RBP>/{positive,negative}_data"
    )
    ap.add_argument(
        "--dataset-id",
        default=None,
        help=(
            "stable name for the dataset, used in the resume fingerprint instead of "
            "--data-root. Pass the original shared-storage path when --data-root points "
            "at a node-local copy of the same cache, so the run resumes across the move. "
            "Defaults to --data-root."
        ),
    )
    ap.add_argument("--rbp-list", type=Path, required=True, help="file with one RBP per line")
    ap.add_argument("--embedding-dir", type=Path, required=True, help="ProtT5 .npz directory")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--species", default="HUMAN")
    ap.add_argument("--pretrain-rna-model", default="RiNALMo")
    ap.add_argument("--gpuid", type=int, default=0)
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--num-epochs", type=int, default=200)
    ap.add_argument("--learn-rate", type=float, default=1e-3)
    ap.add_argument("--weight-decay", type=float, default=1e-6)
    ap.add_argument("--pos-weight", type=float, default=1.0)
    ap.add_argument("--early-stopping", type=int, default=20)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument(
        "--row-shuffle",
        action="store_true",
        help="read one window per request with true global shuffling, instead of the "
        "default contiguous blocks. Correct but slow here: measured cold, 22.6 windows/s "
        "per thread against 184.3 in blocks of 64, which made the epoch I/O-bound "
        "(49.8 min, H100 at 4.4 of 95 GB). Use it to check that block reading is not "
        "distorting a result.",
    )
    ap.add_argument(
        "--buffer-blocks",
        type=int,
        default=BUFFER_BLOCKS,
        help=(
            "shuffle-buffer depth of the training loader, in blocks, PER WORKER. This is "
            "the dominant memory cost of the run: one block is 64 windows of 515 KB, so "
            f"the default {BUFFER_BLOCKS} costs 2.1 GB per worker and 33.8 GB over 16 of "
            "them, which is what OOM-killed job 24808270 at 90 GB once the validation "
            "loader's own 16 persistent workers were also resident. A deep buffer only "
            "earns its memory on a filesystem where random reads are expensive: with the "
            "cache staged on node-local NVMe, 8 is enough and costs 264 MB per worker."
        ),
    )
    ap.add_argument(
        "--val-workers",
        type=int,
        default=None,
        help=(
            "workers for the validation loader; defaults to min(4, --workers). Validation "
            "sweeps its windows once per epoch in order, so it needs few workers, and "
            "every extra one is a resident process competing for the same RAM as the "
            "training loader's."
        ),
    )
    ap.add_argument(
        "--readout",
        choices=("gpool", "centre"),
        default="centre",
        help=(
            "how the RNA encoder hands the window to the cross-attention. gpool is upstream "
            "MuSIC's: average the 201 positions into one vector, so the attention runs over "
            "the protein's residues alone and the position of the site is gone before the "
            "protein is ever consulted. centre (default here) keeps all 201 positions, lets "
            "every nucleotide query the protein, and reads the prediction from the centre "
            "position -- the one the label is actually about. This is the single difference "
            "between this code and the original gpool run, which scored 0.6809 on the held-out set."
        ),
    )
    ap.add_argument(
        "--scheduler",
        choices=("warmup", "cosine"),
        default="warmup",
        help=(
            "warmup (default) is upstream MuSIC's own schedule: linear from --learn-rate to "
            "8x it over --num-epochs, with no decay. cosine decays to --learn-rate/100 and "
            "is for the fine-tune, where the point is to let the model settle."
        ),
    )
    ap.add_argument(
        "--init-weights",
        type=Path,
        default=None,
        help=(
            "start from these weights with a fresh optimiser and scheduler. Unlike resuming, "
            "this deliberately drops the Adam moments and the epoch counter, so it is a new "
            "run that happens to begin at a trained point -- which is what a fine-tune is."
        ),
    )
    ap.add_argument(
        "--amp",
        default="bf16",
        choices=["bf16", "fp16", "off"],
        help="mixed precision for the forward pass. bf16 (default) has float32's exponent "
        "range, so it needs no loss scaling and cannot silently underflow a gradient; the "
        "cached inputs are float16 already, so float32 would mean widening every window "
        "only to feed Tensor Cores that prefer the narrow type. The loss, the metrics and "
        "the master weights stay float32. Use off to reproduce upstream's numerics exactly.",
    )
    ap.add_argument(
        "--no-resume",
        action="store_true",
        help="ignore any last.pth in --out-dir and train from scratch. By default the run "
        "continues where the previous chunk stopped, which is what lets it survive the "
        "24 h wall every GPU partition here imposes.",
    )
    ap.add_argument(
        "--shuffle-rbp-embeddings",
        type=int,
        default=None,
        metavar="SEED",
        help="control run: permute the protein embeddings across RBPs with this seed. "
        "If the model scores as well as with the real ones, it is ignoring RBP identity.",
    )
    return ap.parse_args()


def main() -> None:
    """Train the joint model and write weights, logs and per-RBP metrics to ``--out-dir``."""
    args = parse_args()
    # Resolved here rather than in parse_args so the fingerprint sees a value either way:
    # an unstaged run fingerprints on its data root exactly as it did before this option
    # existed, keeping checkpoints from earlier runs resumable.
    if args.dataset_id is None:
        args.dataset_id = str(args.data_root)
    # Validation reads its windows once per epoch in order; more workers than this buys
    # nothing and each one is a resident process taking RAM from the training loader.
    if args.val_workers is None:
        args.val_workers = min(4, args.workers)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        # Append, never truncate: with resume there are several chunks per run, and mode
        # "w" would erase the earlier chunks' log every time SLURM requeued the job.
        handlers=[
            logging.FileHandler(args.out_dir / "train.log", mode="a"),
            logging.StreamHandler(),
        ],
    )
    torch.manual_seed(args.seed)
    device = f"cuda:{args.gpuid}" if torch.cuda.is_available() else "cpu"
    amp_dtype = {"bf16": torch.bfloat16, "fp16": torch.float16, "off": None}[args.amp]

    if device.startswith("cuda"):
        # Every batch has the same shape, [B, 201, 1282], so cuDNN's autotuner pays for
        # itself once in the first steps and then picks the fastest kernels for the whole
        # run. It is off by default because it is counterproductive for varying shapes.
        torch.backends.cudnn.benchmark = True
        # TF32 for the float32 matmuls that remain outside autocast. On an H100 this is
        # most of the gain available for free; the precision it drops is well below the
        # float16 the inputs are already stored in.
        torch.backends.cuda.matmul.allow_tf32 = True
        torch.backends.cudnn.allow_tf32 = True
        LOG.info(
            "device %s (%s), torch %s, amp %s",
            device,
            torch.cuda.get_device_name(args.gpuid),
            torch.__version__,
            args.amp,
        )
    else:
        LOG.info("device %s, torch %s, amp %s", device, torch.__version__, args.amp)

    rbps = [r.strip() for r in args.rbp_list.read_text().split() if r.strip()]
    LOG.info("%d RBPs: %s", len(rbps), " ".join(rbps))

    rbp_emb = RbpEmbeddings(args.embedding_dir, rbps, args.species)
    if args.shuffle_rbp_embeddings is not None:
        rbp_emb = rbp_emb.shuffled(args.shuffle_rbp_embeddings)
        LOG.warning("CONTROL RUN: protein embeddings are permuted across RBPs")
    rbp_emb.to(device)

    if args.row_shuffle:
        train_set = load_split(
            args.data_root, rbps, rbp_emb.index, "train", args.pretrain_rna_model
        )
        val_set = load_split(args.data_root, rbps, rbp_emb.index, "val", args.pretrain_rna_model)
        train_loader = make_loader(train_set, args.batch_size, shuffle=True, workers=args.workers)
        val_loader = make_loader(val_set, args.batch_size, shuffle=False, workers=args.workers)
    else:
        train_set = load_split_blocks(
            args.data_root,
            rbps,
            rbp_emb.index,
            "train",
            args.pretrain_rna_model,
            buffer_blocks=args.buffer_blocks,
            seed=args.seed,
        )
        # Validation needs no shuffling at all, so it reads blocks in order: one buffer
        # block means a plain sequential sweep, which is the fastest pattern there is.
        val_set = load_split_blocks(
            args.data_root,
            rbps,
            rbp_emb.index,
            "val",
            args.pretrain_rna_model,
            buffer_blocks=1,
            seed=args.seed,
        )
        train_loader = make_block_loader(train_set, args.batch_size, args.workers, drop_last=True)
        val_loader = make_block_loader(val_set, args.batch_size, args.val_workers, drop_last=False)

    model = MuSIC(dim=rbp_emb.dim, n_heads=8, readout=args.readout).to(device)
    optimizer = torch.optim.Adam(
        model.parameters(), lr=args.learn_rate, betas=(0.9, 0.999), weight_decay=args.weight_decay
    )
    if args.scheduler == "warmup":
        scheduler = GradualWarmupScheduler(
            optimizer, multiplier=8, total_epoch=float(args.num_epochs), after_scheduler=None
        )
    else:
        # Cosine decay to ~0, for the fine-tune. Upstream's warmup only ever climbs
        # (1e-3 -> 8e-3, after_scheduler=None), which is survivable for their 10,000-window
        # per-RBP epoch but not for ours at 630,000: job 24819970's own *training* loss rose
        # from 0.6286 at epoch 26 to 0.6722 at epoch 38, i.e. the optimiser was being thrown
        # out of the minimum rather than overfitting it.
        scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(
            optimizer, T_max=args.num_epochs, eta_min=args.learn_rate / 100
        )
    criterion = nn.BCEWithLogitsLoss(pos_weight=torch.tensor(args.pos_weight, device=device))

    best_path = args.out_dir / "model_best.pth"
    last_path = args.out_dir / "last.pth"
    best_auc, best_epoch, start_epoch = 0.0, 0, 1
    history: list[dict] = []

    fp = fingerprint(args, rbps)
    state = None if args.no_resume else load_checkpoint(last_path, fp)
    # Only on a genuinely fresh start: a requeued chunk must continue from its own
    # checkpoint, not silently rewind to the weights the run was seeded from.
    if state is None and args.init_weights is not None:
        seed_state = torch.load(args.init_weights, map_location=device)
        model.load_state_dict(seed_state.get("model", seed_state))
        LOG.info("initialised weights from %s (fresh optimiser and scheduler)", args.init_weights)
    if state is not None:
        model.load_state_dict(state["model"])
        optimizer.load_state_dict(state["optimizer"])
        scheduler.load_state_dict(state["scheduler"])
        best_auc, best_epoch = state["best_auc"], state["best_epoch"]
        history = state["history"]
        start_epoch = state["epoch"] + 1
        set_rng_state(state.get("rng"))
        LOG.info(
            "continuing at epoch %d/%d, best val AUROC %.4f at epoch %d",
            start_epoch,
            args.num_epochs,
            best_auc,
            best_epoch,
        )
        if state.get("stopped"):
            LOG.info(
                "this run already early-stopped at epoch %d (best %d); nothing to do",
                state["epoch"],
                best_epoch,
            )
            return
        if start_epoch > args.num_epochs:
            LOG.info("nothing left to do: %d epochs already done", state["epoch"])
            return

    for epoch in range(start_epoch, args.num_epochs + 1):
        t0 = time.time()
        # Reshuffle the block order. Without this the block loader replays one order for
        # the whole run, and on a resumed chunk it would replay the order of epoch 0.
        if hasattr(train_set, "set_epoch"):
            train_set.set_epoch(epoch)
        t_met = train_epoch(model, device, train_loader, rbp_emb, criterion, optimizer, amp_dtype)
        v_met, y_all, p_all, r_all = evaluate(
            model, device, val_loader, rbp_emb, criterion, amp_dtype
        )
        scheduler.step()

        improved = v_met.auc > best_auc
        if improved:
            best_auc, best_epoch = v_met.auc, epoch
            torch.save(model.state_dict(), best_path)
            (args.out_dir / "val_per_rbp.json").write_text(
                json.dumps(per_rbp_metrics(y_all, p_all, r_all, rbps), indent=1)
            )

        t_loss = sum(t_met.other) / len(t_met.other) if t_met.other else float("nan")
        v_loss = sum(v_met.other) / len(v_met.other) if v_met.other else float("nan")
        LOG.info(
            "epoch %3d  train loss %.4f auc %.4f | val loss %.4f auc %.4f%s  lr %.2e  %.0fs",
            epoch,
            t_loss,
            t_met.auc,
            v_loss,
            v_met.auc,
            "  <- best" if improved else "",
            scheduler.get_lr()[0],
            time.time() - t0,
        )
        history.append(
            {
                "epoch": epoch,
                "train_loss": t_loss,
                "train_auc": t_met.auc,
                "val_loss": v_loss,
                "val_auc": v_met.auc,
                "seconds": time.time() - t0,
            }
        )
        (args.out_dir / "history.json").write_text(json.dumps(history, indent=1))

        stop = epoch - best_epoch > args.early_stopping
        # Checkpoint at every epoch boundary, so a wall-clock kill or a preemption costs
        # at most the epoch in progress. `stop` is stored too: without it, a requeue
        # after an early stop would resume at the next epoch and train on past the point
        # the run had already decided to end.
        save_checkpoint(
            last_path,
            {
                "fingerprint": fp,
                "epoch": epoch,
                "model": model.state_dict(),
                "optimizer": optimizer.state_dict(),
                "scheduler": scheduler.state_dict(),
                "best_auc": best_auc,
                "best_epoch": best_epoch,
                "history": history,
                "rng": rng_state(),
                "stopped": stop,
            },
        )

        if stop:
            LOG.info("early stop at epoch %d (best %d)", epoch, best_epoch)
            break

    (args.out_dir / "run.json").write_text(
        json.dumps(
            {
                "rbps": rbps,
                "n_rbps": len(rbps),
                "best_val_auc": best_auc,
                "best_epoch": best_epoch,
                "n_train": len(train_set),
                "n_val": len(val_set),
                "args": {k: str(v) for k, v in vars(args).items()},
            },
            indent=1,
        )
    )
    LOG.info("done: best val AUROC %.4f at epoch %d -> %s", best_auc, best_epoch, best_path)


if __name__ == "__main__":
    main()
