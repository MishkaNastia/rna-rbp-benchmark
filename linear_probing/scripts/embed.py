"""Step 2 of the linear probing experiment: frozen embeddings of the site table, one model.

Run from the repository root, in the model's environment (``linear_probing/embed.yaml``)::

    python linear_probing/scripts/embed.py --model dnabert2       # coral
    python linear_probing/scripts/embed.py --model rna_fm         # coral-rna-fm
    python linear_probing/scripts/embed.py --model rinalmo_mega   # coral-rna-fm
    python linear_probing/scripts/embed.py --model hydra_rna      # coral-hydra-rna
    python linear_probing/scripts/embed.py --model rna_fm --limit 2000   # check run
    python linear_probing/scripts/embed.py --model rna_fm --resume       # after a time-out
    python linear_probing/scripts/embed.py --model rna_fm --group 0      # extension group 0

Writes ``<embedding_dir>/<model>/`` (``<embedding_dir>/debug-<limit>/<model>/`` with
``--limit``): ``target.npy``, ``mean.npy``, ``progress.json`` and, when every row is done,
``manifest.json`` (see :mod:`linear_probing.embed`).
"""

import argparse
import json
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from linear_probing.config import CONFIG_FILE, load_config
from linear_probing.embed import (
    EMBED_CONFIG_FILE,
    EmbeddingStore,
    build_encoder,
    embed_sites,
    load_embed_config,
    read_sites,
    to_alphabet,
)
from linear_probing.extension import group_config, load_extension

MODELS = ("dnabert2", "rna_fm", "rinalmo_mega", "hydra_rna")


def log(message: str) -> None:
    """One timestamped line on stdout, flushed (batch logs)."""
    print(f"[{datetime.now():%H:%M:%S}] {message}", flush=True)


def main() -> None:
    """Embed the site table with one model and write the manifest."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--model", required=True, choices=MODELS)
    parser.add_argument("--limit", type=int, help="encode only the first N sites (check run)")
    parser.add_argument("--out", help="output folder (default from embed.yaml)")
    parser.add_argument("--batch-size", type=int, help="windows per batch (default from config)")
    parser.add_argument("--check-batches", type=int, help="batches re-encoded one at a time")
    parser.add_argument("--resume", action="store_true", help="continue an unfinished run")
    parser.add_argument("--device", help="default cuda if available, else cpu")
    parser.add_argument("--config", default=str(CONFIG_FILE), help="shared config YAML")
    parser.add_argument("--embed-config", default=str(EMBED_CONFIG_FILE), help="step 2 YAML")
    parser.add_argument(
        "--group", type=int, help="extension: embed group K of extension.yaml instead"
    )
    args = parser.parse_args()

    import torch

    cfg = load_config(args.config)
    if args.group is not None:
        cfg = group_config(cfg, load_extension(cfg), args.group)
    ecfg = load_embed_config(cfg, args.embed_config)
    settings = ecfg["models"][args.model]
    device = args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    batch_size = args.batch_size or settings["batch_size"]
    check_batches = ecfg["check_batches"] if args.check_batches is None else args.check_batches
    folder = f"debug-{args.limit}/{args.model}" if args.limit else args.model
    out = Path(args.out or Path(cfg["paths"]["embedding_dir"]) / folder)

    began = time.perf_counter()
    sites, digest = read_sites(cfg["paths"]["sites_dir"])
    log(f"site table: {len(sites):,} rows, hash {digest[:12]}, matches its manifest")
    if args.limit:
        sites = sites.iloc[: args.limit]
    encoder = build_encoder(args.model, settings, device)
    log(f"{args.model} loaded on {device} ({time.perf_counter() - began:.0f} s)")

    identity = {"model": args.model, "table_hash": digest, "limit": args.limit}
    store = EmbeddingStore(out, len(sites), settings["dim"], identity, resume=args.resume)
    if store.rows_done:
        log(f"resuming at row {store.rows_done:,}")
    if device.startswith("cuda"):
        torch.cuda.reset_peak_memory_stats()
    run = embed_sites(
        encoder,
        to_alphabet(sites["seq"].tolist(), encoder.alphabet),
        sites["clip_index"].tolist(),
        store,
        batch_size,
        check_batches=check_batches,
        commit_every=ecfg["commit_every"],
        log=log,
    )
    nonfinite = store.nonfinite()
    commit = subprocess.run(
        ["git", "-C", str(REPO), "rev-parse", "HEAD"], check=False, capture_output=True, text=True
    ).stdout.strip()
    manifest = {
        **store.identity,
        "created": datetime.now().astimezone().isoformat(timespec="seconds"),
        "complete": store.rows_done == len(sites),
        "vectors": {
            "target": "final-layer state of the token holding the crosslink nucleotide",
            "mean": "average of the final-layer states of the window's nucleotide tokens",
        },
        "encoder": encoder.describe(),
        "alignment": encoder.summary(),
        "run": {
            **run,
            "batch_size": batch_size,
            "resumed": run["rows_encoded"] != len(sites),
            "peak_gpu_gib": round(torch.cuda.max_memory_allocated() / 2**30, 2)
            if device.startswith("cuda")
            else None,
        },
        "nonfinite": nonfinite,
        "git_commit": commit or None,
        "settings": settings,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, default=str) + "\n")
    log(f"aligned windows: {manifest['alignment']['aligned_windows']:,} (this run)")
    log(f"batched vs one-at-a-time, max |diff|: {run['check_max_abs_diff']}")
    log(f"non-finite values: {nonfinite}; {run['windows_per_second']:,} windows/s")
    log(f"written to {out}")
    if any(nonfinite.values()):
        sys.exit(1)


if __name__ == "__main__":
    main()
