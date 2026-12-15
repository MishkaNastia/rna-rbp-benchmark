"""Step 2: frozen final-layer embeddings of the site table (``conf/probing/embed.yaml``).

Every model reads the site table's CSV copy (``sites.csv.gz``, the one every environment can
read), checks its content hash against the table's ``manifest.json`` and encodes the windows
in table order. Per window it keeps two float32 vectors of the final layer:

- ``target``: the token of the crosslink nucleotide (:mod:`src.probing.tokens`);
- ``mean``: the average over the window's nucleotide tokens (no special or padding tokens).

They go to ``target.npy`` and ``mean.npy`` (``[sites, dim]``, written as memmaps) with
``progress.json`` (resume point) and, at the end, ``manifest.json``.

The models are frozen: ``eval()``, no gradients (``torch.inference_mode``), no masking.
DNABERT-2, RNA-FM and RiNALMo-mega run in float32; HydraRNA in float16
(:mod:`src.probing.embed_hydra_rna`). Heavy libraries are imported inside the encoders, so
this module imports with NumPy, pandas and PyYAML alone, in Python 3.9 too.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import time
from collections import Counter
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml
from numpy.lib.format import open_memmap

from src.probing.tokens import bpe_layout, per_nucleotide_layout, pool

EMBED_CONFIG_FILE = Path(__file__).resolve().parents[2] / "conf" / "probing" / "embed.yaml"
SITES_CSV = "sites.csv.gz"
# The columns of the site table's content hash, as src.probing.sites.HASH_COLUMNS.
HASH_COLUMNS = ["site_id", "seq", "clip_index", "label"]
VECTORS = ("target", "mean")


# ---------------------------------------------------------------- config and site table


def load_embed_config(cfg: Mapping[str, Any], path: str | Path = EMBED_CONFIG_FILE) -> dict:
    """Read step 2's settings and fill in the paths of the shared config.

    Parameters
    ----------
    cfg : dict
        :func:`src.probing.config.load_config`; its ``paths`` fill the ``{...}`` fields.
    path : str or Path, default ``conf/probing/embed.yaml``

    Returns
    -------
    dict
    """

    def fill(value: Any) -> Any:
        if isinstance(value, str):
            return value.format(**cfg["paths"])
        if isinstance(value, dict):
            return {key: fill(item) for key, item in value.items()}
        return value

    with open(path, encoding="utf-8") as handle:
        return fill(yaml.safe_load(handle))


def table_hash(sites: pd.DataFrame) -> str:
    """Content hash of a site table, computed as :func:`src.probing.sites.table_hash`."""
    digest = hashlib.sha256()
    columns = [sites[column].astype(str).tolist() for column in HASH_COLUMNS]
    for values in zip(*columns):
        digest.update(("\t".join(values) + "\n").encode())
    return digest.hexdigest()


def read_sites(sites_dir: str | Path) -> tuple[pd.DataFrame, str]:
    """The site table (CSV copy), checked against its manifest.

    Parameters
    ----------
    sites_dir : str or Path
        Folder with ``sites.csv.gz`` and ``manifest.json`` (step 1).

    Returns
    -------
    sites : pandas.DataFrame
        ``site_id``, ``RBP``, ``split``, ``label``, ``gene_id``, ``clip_index``, ``seq``.
    table_hash : str

    Raises
    ------
    ValueError
        If the row count or the content hash differs from the manifest.
    """
    sites_dir = Path(sites_dir)
    manifest = json.loads((sites_dir / "manifest.json").read_text())
    text = {name: str for name in ("site_id", "RBP", "split", "gene_id", "seq")}
    sites = pd.read_csv(sites_dir / SITES_CSV, dtype=text)
    if len(sites) != manifest["sites"]:
        raise ValueError(f"{len(sites)} rows, the manifest says {manifest['sites']}")
    digest = table_hash(sites)
    if digest != manifest["table_hash"]:
        raise ValueError(f"table hash {digest} differs from the manifest's")
    return sites, digest


def to_alphabet(seqs: Sequence[str], alphabet: str) -> list[str]:
    """Windows in the letters a model reads: ``DNA`` as stored (T), ``RNA`` with T -> U."""
    if alphabet == "DNA":
        return list(seqs)
    if alphabet == "RNA":
        return [seq.replace("T", "U") for seq in seqs]
    raise ValueError(f"unknown alphabet {alphabet!r}")


# ---------------------------------------------------------------- writing


class EmbeddingStore:
    """``target.npy`` and ``mean.npy`` as float32 memmaps, with a resume point.

    Parameters
    ----------
    out_dir : str or Path
    rows, dim : int
        Shape of each array.
    identity : dict
        What the arrays hold (model, table hash, rows, limit); a resumed store must match.
    resume : bool
        Continue an existing store from its ``progress.json``; without it an existing
        store is an error.

    Attributes
    ----------
    rows_done : int
        Rows written and flushed so far.
    """

    def __init__(
        self, out_dir: str | Path, rows: int, dim: int, identity: dict, resume: bool = False
    ) -> None:
        self.out_dir = Path(out_dir)
        self.progress = self.out_dir / "progress.json"
        self.identity = {**identity, "rows": rows, "dim": dim}
        if self.progress.exists():
            if not resume:
                raise FileExistsError(f"{self.out_dir} holds a run; pass resume to continue it")
            state = json.loads(self.progress.read_text())
            if state["identity"] != self.identity:
                raise ValueError(f"{self.out_dir} holds another run: {state['identity']}")
            self.rows_done = int(state["rows_done"])
            mode = "r+"
        else:
            if (self.out_dir / "manifest.json").exists():
                raise FileExistsError(f"{self.out_dir} holds a finished run")
            self.out_dir.mkdir(parents=True, exist_ok=True)
            self.rows_done = 0
            mode = "w+"
        self.arrays = {
            name: open_memmap(
                self.out_dir / f"{name}.npy", mode=mode, dtype=np.float32, shape=(rows, dim)
            )
            for name in VECTORS
        }
        if mode == "w+":
            self.commit(0)

    def write(self, start: int, target: np.ndarray, mean: np.ndarray) -> None:
        """Put one batch's vectors at rows ``start:start + len(target)``."""
        self.arrays["target"][start : start + len(target)] = target
        self.arrays["mean"][start : start + len(mean)] = mean

    def commit(self, rows_done: int) -> None:
        """Flush the arrays, then record ``rows_done`` (written atomically)."""
        for array in getattr(self, "arrays", {}).values():
            array.flush()
        temporary = self.progress.with_suffix(".tmp")
        temporary.write_text(json.dumps({"identity": self.identity, "rows_done": rows_done}))
        os.replace(temporary, self.progress)
        self.rows_done = rows_done

    def nonfinite(self, chunk: int = 65536) -> dict[str, int]:
        """Number of NaN or infinite values in each array."""
        counts = {}
        for name, array in self.arrays.items():
            counts[name] = int(
                sum(
                    np.count_nonzero(~np.isfinite(array[i : i + chunk]))
                    for i in range(0, len(array), chunk)
                )
            )
        return counts


def embed_sites(
    encoder: Any,
    seqs: Sequence[str],
    clip_indices: Sequence[int],
    store: EmbeddingStore,
    batch_size: int,
    check_batches: int = 0,
    commit_every: int = 100,
    log: Callable[[str], None] = print,
) -> dict[str, Any]:
    """Encode every window from ``store.rows_done`` on, in order, and write the vectors.

    Parameters
    ----------
    encoder
        Has ``encode(seqs, clip_indices, rows=None)`` returning ``(target, mean)`` NumPy
        arrays ``[batch, dim]``; ``rows`` (global row numbers) is given for the stored
        batches only, so the encoder records statistics once.
    seqs, clip_indices : sequence
        All windows (in the model's letters) and their crosslink positions.
    store : EmbeddingStore
    batch_size : int
    check_batches : int, default 0
        The first this many batches of a run that starts at row 0 are encoded again one
        window at a time; the largest absolute differences are returned.
    commit_every : int, default 100
        Batches between resume points.
    log : callable, default print
        Progress lines (about ten per run).

    Returns
    -------
    dict
        ``rows_encoded`` (this run); ``seconds`` (the whole loop), of which
        ``check_seconds`` (the one-at-a-time check) and ``first_batch_seconds`` (includes
        GPU warm-up); ``windows_per_second``, the speed of batched encoding and writing
        without the check and the first batch (all batches if there is only one), the
        figure that sizes a full run; ``check_windows``; ``check_max_abs_diff`` (per vector).

    Raises
    ------
    ValueError
        If a batch's vectors have the wrong shape or are not finite.
    """
    total, start_row = len(seqs), store.rows_done
    starts = list(range(start_row, total, batch_size))
    report_every = max(1, len(starts) // 10)
    checked, diff = 0, dict.fromkeys(VECTORS, 0.0)
    check_seconds, first_batch_seconds, first_batch_rows = 0.0, 0.0, 0
    began = time.perf_counter()
    for number, start in enumerate(starts):
        stop = min(start + batch_size, total)
        batch, clips = list(seqs[start:stop]), list(clip_indices[start:stop])
        tick = time.perf_counter()
        target, mean = encoder.encode(batch, clips, rows=list(range(start, stop)))
        for name, vectors in zip(VECTORS, (target, mean)):
            if vectors.shape != (stop - start, store.identity["dim"]):
                raise ValueError(f"rows {start}:{stop}: {name} has shape {vectors.shape}")
            if not np.isfinite(vectors).all():
                raise ValueError(f"rows {start}:{stop}: {name} is not finite")
        store.write(start, target, mean)
        if number == 0:
            first_batch_seconds, first_batch_rows = time.perf_counter() - tick, stop - start
        if start_row == 0 and number < check_batches and len(batch) > 1:
            tick = time.perf_counter()
            for i, (seq, clip) in enumerate(zip(batch, clips)):
                alone = encoder.encode([seq], [clip])
                for name, batched, single in zip(VECTORS, (target, mean), alone):
                    diff[name] = max(diff[name], float(np.abs(batched[i] - single[0]).max()))
            checked += len(batch)
            check_seconds += time.perf_counter() - tick
        if (number + 1) % commit_every == 0 or stop == total:
            store.commit(stop)
        if (number + 1) % report_every == 0 or stop == total:
            elapsed = time.perf_counter() - began - check_seconds
            rate = (stop - start_row) / max(elapsed, 1e-9)
            log(f"{stop:,} / {total:,} windows, {rate:,.0f} windows/s (without the check)")
    seconds = time.perf_counter() - began
    rows, busy = total - start_row, seconds - check_seconds
    if len(starts) > 1:  # leave out the first batch's warm-up
        rows, busy = rows - first_batch_rows, busy - first_batch_seconds
    return {
        "rows_encoded": total - start_row,
        "seconds": round(seconds, 1),
        "check_seconds": round(check_seconds, 1),
        "first_batch_seconds": round(first_batch_seconds, 2),
        "windows_per_second": round(rows / max(busy, 1e-9), 1),
        "check_windows": checked,
        "check_max_abs_diff": diff,
    }


# ---------------------------------------------------------------- encoders (PyTorch)


def _file_sha256(path: Path) -> str | None:
    """SHA-256 of a small file (configs, vocabularies), or None if it is missing."""
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else None


class _TorchEncoder:
    """What every PyTorch encoder shares: device, frozen model, description."""

    name = ""
    alphabet = ""

    def __init__(self, weights: str, device: str) -> None:
        import torch

        self.torch = torch
        self.weights = Path(weights)
        self.device = device
        self.stats: dict[str, Any] = {}

    def _freeze(self, model: Any) -> Any:
        model.to(self.device)
        model.eval()
        for parameter in model.parameters():
            parameter.requires_grad_(False)
        return model

    def describe(self) -> dict[str, Any]:
        """Model, weights, precision and library versions, for the manifest."""
        torch = self.torch
        return {
            "model": self.name,
            "weights": str(self.weights),
            "config_sha256": _file_sha256(self.weights / "config.json"),
            "dtype": "float32",
            "device": self.device,
            "gpu": torch.cuda.get_device_name(0) if self.device.startswith("cuda") else None,
            "torch": torch.__version__,
            "python": platform.python_version(),
        }

    def summary(self) -> dict[str, Any]:
        """Statistics recorded over the stored batches."""
        return dict(self.stats)


class MultimoleculeEncoder(_TorchEncoder):
    """RNA-FM or RiNALMo-mega (multimolecule): one token per nucleotide, float32.

    Parameters
    ----------
    name : {"rna_fm", "rinalmo_mega"}
    weights : str
        Snapshot folder of the Hugging Face model.
    device : str
    """

    alphabet = "RNA"

    def __init__(self, name: str, weights: str, device: str) -> None:
        super().__init__(weights, device)
        self.name = name
        if name == "rna_fm":
            from src.coral_pipeline.rna_fm import load_rna_fm

            loaded = load_rna_fm(str(self.weights), coral_hidden_size=1)
            self.model, self.tokenizer = loaded.backbone, loaded.tokenizer
        elif name == "rinalmo_mega":
            from multimolecule import RiNALMoModel, RnaTokenizer

            self.model = RiNALMoModel.from_pretrained(str(self.weights))
            self.tokenizer = RnaTokenizer.from_pretrained(str(self.weights))
        else:
            raise ValueError(f"not a multimolecule model: {name}")
        self._freeze(self.model)
        ids = self.tokenizer.convert_tokens_to_ids(list("ACGU"))
        self.letter_ids = dict(zip("ACGU", ids))
        self.start_id, self.end_id = self.tokenizer.cls_token_id, self.tokenizer.eos_token_id

    def encode(
        self, seqs: list[str], clip_indices: list[int], rows: list[int] | None = None
    ) -> tuple[np.ndarray, np.ndarray]:
        """Target and mean vectors of a batch (see :func:`embed_sites`)."""
        torch = self.torch
        batch = self.tokenizer(seqs, return_tensors="pt", padding=True)
        if not bool(batch["attention_mask"].all()):
            raise ValueError("windows of one length must not need padding")
        target, mask = per_nucleotide_layout(
            batch["input_ids"].numpy(),
            seqs,
            clip_indices,
            self.letter_ids,
            self.start_id,
            self.end_id,
        )
        with torch.inference_mode():
            states = self.model(
                input_ids=batch["input_ids"].to(self.device),
                attention_mask=batch["attention_mask"].to(self.device),
            ).last_hidden_state.float()
            vectors = pool(states, target, torch.as_tensor(mask, device=self.device))
        if rows is not None:
            self.stats["aligned_windows"] = self.stats.get("aligned_windows", 0) + len(seqs)
        return vectors[0].cpu().numpy(), vectors[1].cpu().numpy()


class DNABERT2Encoder(_TorchEncoder):
    """DNABERT-2 (BPE tokens), float32, from the CORAL repo's local copy.

    The target is the BPE token that holds the crosslink nucleotide; it usually also holds
    some of its neighbours, and the span lengths are counted in ``summary()``. The mean is a
    plain average over the BPE tokens, not weighted by their length.
    """

    name = "dnabert2"
    alphabet = "DNA"

    def __init__(self, weights: str, device: str) -> None:
        super().__init__(weights, device)
        from transformers import AutoModel, AutoTokenizer

        self.tokenizer = AutoTokenizer.from_pretrained(str(self.weights), trust_remote_code=True)
        self.model = self._freeze(
            AutoModel.from_pretrained(str(self.weights), trust_remote_code=True)
        )
        self.stats = {"aligned_windows": 0, "target_span_nt": Counter(), "tokens": Counter()}

    def encode(
        self, seqs: list[str], clip_indices: list[int], rows: list[int] | None = None
    ) -> tuple[np.ndarray, np.ndarray]:
        """Target and mean vectors of a batch (see :func:`embed_sites`)."""
        from src.coral_pipeline.tokenization import rna_offset_mapping

        torch = self.torch
        offsets = rna_offset_mapping(self.tokenizer, seqs)
        batch = self.tokenizer(seqs, padding=True, return_tensors="pt", return_token_type_ids=False)
        ids, attention = batch["input_ids"], batch["attention_mask"]
        lengths = attention.sum(1).tolist()
        if lengths != [len(spans) for spans in offsets]:
            raise ValueError("the padded and the offset tokenizations differ")
        texts = [
            self.tokenizer.convert_ids_to_tokens(ids[i, :n].tolist()) for i, n in enumerate(lengths)
        ]
        target, mask, spans = bpe_layout(offsets, texts, seqs, clip_indices, ids.shape[1])
        with torch.inference_mode():
            output = self.model(
                input_ids=ids.to(self.device), attention_mask=attention.to(self.device)
            )
            states = output.last_hidden_state if hasattr(output, "last_hidden_state") else output[0]
            vectors = pool(states.float(), target, torch.as_tensor(mask, device=self.device))
        if rows is not None:
            self.stats["aligned_windows"] += len(seqs)
            self.stats["target_span_nt"].update(end - start for start, end in spans)
            self.stats["tokens"].update(int(n) - 2 for n in lengths)
        return vectors[0].cpu().numpy(), vectors[1].cpu().numpy()

    def summary(self) -> dict[str, Any]:
        """Aligned windows, and the counts of target-token lengths and tokens per window."""
        return {
            "aligned_windows": self.stats["aligned_windows"],
            "target_span_nt": dict(sorted(self.stats["target_span_nt"].items())),
            "tokens_per_window": dict(sorted(self.stats["tokens"].items())),
        }


def build_encoder(model: str, settings: Mapping[str, Any], device: str) -> Any:
    """The encoder of one model of ``embed.yaml``.

    Parameters
    ----------
    model : {"dnabert2", "rna_fm", "rinalmo_mega", "hydra_rna"}
    settings : dict
        ``models.<model>`` of the config.
    device : str

    Returns
    -------
    encoder
    """
    if model == "dnabert2":
        encoder = DNABERT2Encoder(settings["weights"], device)
    elif model in ("rna_fm", "rinalmo_mega"):
        encoder = MultimoleculeEncoder(model, settings["weights"], device)
    elif model == "hydra_rna":
        from src.probing.embed_hydra_rna import HydraRNAEncoder

        encoder = HydraRNAEncoder(settings["checkpoint"], settings["dictionary"], device)
    else:
        raise ValueError(f"unknown model {model!r}")
    if encoder.alphabet != settings["alphabet"]:
        raise ValueError(f"{model}: alphabet {encoder.alphabet}, config {settings['alphabet']}")
    return encoder
