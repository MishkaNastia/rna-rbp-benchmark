"""RNA-FM context experiment: does encoding the whole window help score the site?

For each eCLIP site, the trained RNA-FM CORAL variant (:mod:`src.coral_pipeline.rna_fm`,
the collaborator's checkpoint) encodes the site's window of ``data.length`` nt, made in memory from the
rbpkit split file exactly as ``prepare`` makes it. Its head (cross-attention, pooling,
classifier) then scores, against the saved protein states of the RBP:

- ``context``: the ``slice_length`` nucleotide states around the site, cut from RNA-FM's
  encoding of the whole window;
- ``window``: the same nucleotides encoded alone (the window ``prepare`` makes at
  ``slice_length``), with RNA-FM's ``<cls>`` and ``<eos>`` left out like in ``context``;
- whole window (scores only): every state of the window, ``<cls>`` and ``<eos>`` included,
  as the model was trained and as the collaborator's eCLIP run scored it.

Output per source file, in ``<paths.coral_rna_fm_context_dir>/<cell_line>/<RBP>/rep<N>/``:
``context/`` and ``window/`` with ``part-XXXXXX.parquet`` (the site columns of the DNABERT-2
runs plus the slice, the scores and the profiles), and ``processed_shards/``,
``metadata.json`` and ``complete.json`` as in :func:`src.coral_pipeline.predict.predict_windows`.
A stopped run continues after its last finished shard, with the same settings only; a finished
folder whose result settings (``RESULT_SETTINGS``, defined without PyTorch in
:mod:`src.coral_pipeline.rna_fm_context_compare`) differ from the config is refused, not reused.

Importing this module imports ``coral`` (through :mod:`src.coral_pipeline.proteins`): call
:func:`src.coral_pipeline.loading.add_coral_repo` first.
"""

from __future__ import annotations

import hashlib
import json
import logging
import subprocess
import time
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import torch
from transformers import AutoTokenizer

from src.coral_pipeline.predict import OUTPUT_COLUMNS
from src.coral_pipeline.proteins import load_protein_states
from src.coral_pipeline.rna_fm import build_rna_fm_coral, load_rna_fm
from src.coral_pipeline.rna_fm_context_compare import RESULT_SETTINGS
from src.coral_pipeline.train_rna_fm import load_trainable_state
from src.data.pipeline import file_fingerprints, process_file
from src.data.prepare import select_source_files
from src.data.windows import extract_window, window_radius

if TYPE_CHECKING:
    from collections.abc import Sequence

    from omegaconf import DictConfig
    from transformers import PreTrainedTokenizerBase

    from src.coral_pipeline.rna_fm import FrozenRNAFMEncoder, RNAFMCoral

log = logging.getLogger(__name__)

ARMS = ("context", "window")
AUTOCAST_DTYPES = {None: None, "bfloat16": torch.bfloat16, "float16": torch.float16}
PROFILE_DTYPES = ("float16", "float32")


def slice_starts(
    windows: Sequence[str], clip_indices: Sequence[int], slice_length: int
) -> np.ndarray:
    """Start of the ``slice_length``-nt slice around each site in its window.

    The slice is :func:`src.data.windows.extract_window` on the window, shifted inwards at the
    window's ends like a window at the ends of a gene; it is therefore the window ``prepare``
    makes at ``slice_length``.

    Parameters
    ----------
    windows
        Windows of the sites (``seq``).
    clip_indices
        Index of each site in its window (``clip_index``).
    slice_length
        Odd slice length, at most the window length.

    Returns
    -------
    numpy.ndarray
        ``int64`` starts: the slice is ``window[start : start + slice_length]``.
    """
    radius = window_radius(slice_length)
    starts = []
    for window, clip_index in zip(windows, clip_indices, strict=True):
        piece, piece_clip = extract_window(window, int(clip_index), radius)
        if piece is None:
            raise ValueError(f"a window of {len(window)} nt is shorter than the slice")
        starts.append(int(clip_index) - piece_clip)
    return np.asarray(starts, dtype=np.int64)


def _tokens(
    encoder: FrozenRNAFMEncoder, sequences: list[str], device: torch.device
) -> dict[str, torch.Tensor]:
    """RNA-FM tokens of equally long sequences, checked: ``<cls>``, one per nucleotide, ``<eos>``."""
    tokens = encoder.tokenize(sequences)
    ids = tokens["input_ids"]
    length = len(sequences[0])
    if (
        any(len(sequence) != length for sequence in sequences)
        or ids.shape[1] != length + 2
        or not tokens["attention_mask"].all()
        or (ids[:, 0] != encoder.tokenizer.cls_token_id).any()
        or (ids[:, -1] != encoder.tokenizer.eos_token_id).any()
    ):
        raise ValueError(
            "expected sequences of one length, tokenized as <cls>, one token per nucleotide, <eos>"
        )
    return {key: value.to(device) for key, value in tokens.items()}


def _margin(logits: torch.Tensor) -> torch.Tensor:
    """Class 1 minus class 0, as the collaborator's margin, then float32 on the CPU."""
    return (logits[:, 1] - logits[:, 0]).float().cpu()


def head_scores(
    model: RNAFMCoral,
    rna_states: torch.Tensor,
    protein_mask: torch.Tensor,
    protein_states: torch.Tensor,
    residues: torch.Tensor,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Margin and last-layer attention profiles of the head on nucleotide states.

    Every RNA position is a nucleotide (mask of ones): the special tokens are left out.

    Parameters
    ----------
    model
        :class:`~src.coral_pipeline.rna_fm.RNAFMCoral` in eval mode.
    rna_states
        Projected RNA states, ``[rows, nucleotides, hidden]``.
    protein_mask, protein_states
        The protein's attention mask ``[rows, tokens]`` and states ``[rows, tokens, hidden]``.
    residues
        Positions of the protein's residues (no ``<cls>``/``<eos>``), on the model's device.

    Returns
    -------
    margin, protein_to_rna, rna_to_protein
        On the CPU, float32: ``[rows]`` (class 1 minus class 0), ``[rows, heads, nucleotides]``
        (mean over residue queries) and ``[rows, heads, residues]`` (mean over nucleotide
        queries).
    """
    rows, length = rna_states.shape[:2]
    ones = torch.ones(rows, length, dtype=torch.long, device=rna_states.device)
    logits, (rna_to_protein, protein_to_rna) = model.head(
        rna_states, ones, protein_mask, protein_states, output_attentions=True
    )
    return (
        _margin(logits),
        protein_to_rna[:, -1].index_select(2, residues).float().mean(2).cpu(),
        rna_to_protein[:, -1].index_select(3, residues).float().mean(2).cpu(),
    )


def score_sites(
    model: RNAFMCoral,
    windows: Sequence[str],
    starts: np.ndarray,
    protein: dict[str, torch.Tensor],
    slice_length: int,
    batch_size: int,
    autocast: torch.dtype | None = None,
) -> dict[str, np.ndarray]:
    """Score sites against one protein: whole window, ``context`` and ``window``.

    Parameters
    ----------
    model
        Trained :class:`~src.coral_pipeline.rna_fm.RNAFMCoral` in eval mode, with a
        :class:`~src.coral_pipeline.rna_fm.FrozenRNAFMEncoder`.
    windows
        Windows of the sites, all of one length.
    starts
        Slice start in each window (:func:`slice_starts`).
    protein
        Output of :func:`src.coral_pipeline.proteins.load_protein_states`.
    slice_length
        Nucleotides around the site given to the head in ``context`` and ``window``.
    batch_size
        Windows per model call.
    autocast
        ``torch.autocast`` dtype on the model's device, or ``None`` for float32 throughout.

    Returns
    -------
    dict
        Float32 arrays, one row per site: ``whole_window_margin``; and for each arm of
        :data:`ARMS`, ``<arm>_margin``, ``<arm>_protein_to_rna`` (``[sites, heads,
        slice_length]``, mean over protein-residue queries) and ``<arm>_rna_to_protein``
        (``[sites, heads, residues]``, mean over nucleotide queries), from the last
        cross-attention layer, protein ``<cls>``/``<eos>`` left out. A margin is class 1 minus
        class 0.
    """
    encoder = model.rna_encoder
    device = next(model.parameters()).device
    residues = protein["attention_mask"].bool() & ~protein["special_tokens_mask"].bool()
    residues = torch.nonzero(residues).flatten().to(device)
    if not len(residues):
        raise ValueError("protein has no non-special tokens")
    protein_mask = protein["attention_mask"].to(device).unsqueeze(0)
    protein_states = protein["last_hidden_state"].to(device).unsqueeze(0)
    positions = torch.arange(slice_length, device=device)
    scores: dict[str, list[torch.Tensor]] = {"whole_window_margin": []}
    for arm in ARMS:
        scores.update(
            {f"{arm}_margin": [], f"{arm}_protein_to_rna": [], f"{arm}_rna_to_protein": []}
        )

    with (
        torch.inference_mode(),
        torch.autocast(device.type, dtype=autocast, enabled=autocast is not None),
    ):
        for first in range(0, len(windows), batch_size):
            batch = list(windows[first : first + batch_size])
            batch_starts = starts[first : first + batch_size]
            rows = len(batch)
            masks = protein_mask.expand(rows, -1)
            states = protein_states.expand(rows, -1, -1)

            tokens = _tokens(encoder, batch, device)
            encoded = encoder(**tokens)
            scores["whole_window_margin"].append(
                _margin(model.head(encoded, tokens["attention_mask"], masks, states))
            )
            # nucleotide i of a window is token 1 + i (token 0 is <cls>)
            index = 1 + torch.as_tensor(batch_starts, device=device)[:, None] + positions
            context = encoded[torch.arange(rows, device=device)[:, None], index]
            pieces = [w[s : s + slice_length] for w, s in zip(batch, batch_starts, strict=True)]
            alone = encoder(**_tokens(encoder, pieces, device))[:, 1:-1]
            for arm, arm_states in zip(ARMS, (context, alone), strict=True):
                margin, protein_to_rna, rna_to_protein = head_scores(
                    model, arm_states, masks, states, residues
                )
                scores[f"{arm}_margin"].append(margin)
                scores[f"{arm}_protein_to_rna"].append(protein_to_rna)
                scores[f"{arm}_rna_to_protein"].append(rna_to_protein)
    return {key: torch.cat(values).numpy() for key, values in scores.items()}


def _profile_column(values: np.ndarray, dtype: str) -> pa.Array:
    """One flattened ``[heads, positions]`` profile per row, as an Arrow list column."""
    flat = values.reshape(len(values), -1).astype(dtype)
    offsets = np.arange(0, flat.size + 1, flat.shape[1], dtype=np.int32)
    return pa.ListArray.from_arrays(pa.array(offsets), pa.array(flat.reshape(-1)))


def _write_table(path: Path, columns: dict[str, Any]) -> None:
    """Write a Parquet file through a temporary file, so a stopped run leaves no partial file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".parquet.tmp")
    pq.write_table(pa.table(columns), temporary, compression="zstd")
    temporary.replace(path)


def arm_columns(scores: dict[str, np.ndarray], arm: str, profile_dtype: str) -> dict[str, pa.Array]:
    """Score and profile columns of one arm, named as in the DNABERT-2 runs where they match.

    ``interaction_probability`` is the sigmoid of ``margin``; ``prediction`` is ``margin >= 0``,
    as in the collaborator's metrics. The ``context`` arm also gets the whole-window scores.
    """
    margin = torch.from_numpy(scores[f"{arm}_margin"])
    protein_to_rna, rna_to_protein = (
        scores[f"{arm}_protein_to_rna"],
        scores[f"{arm}_rna_to_protein"],
    )
    count = len(margin)
    columns = {
        "margin": pa.array(margin.numpy(), type=pa.float32()),
        "interaction_probability": pa.array(margin.sigmoid().numpy(), type=pa.float32()),
        "prediction": pa.array((margin >= 0).numpy().astype(np.int8), type=pa.int8()),
        "protein_to_rna_profile": _profile_column(protein_to_rna, profile_dtype),
        "rna_to_protein_profile": _profile_column(rna_to_protein, profile_dtype),
        "rna_token_count": pa.array([protein_to_rna.shape[2]] * count, type=pa.int16()),
        "protein_token_count": pa.array([rna_to_protein.shape[2]] * count, type=pa.int16()),
        "attention_heads": pa.array([protein_to_rna.shape[1]] * count, type=pa.int8()),
    }
    if arm == "context":
        whole = torch.from_numpy(scores["whole_window_margin"])
        columns["whole_window_margin"] = pa.array(whole.numpy(), type=pa.float32())
        columns["whole_window_probability"] = pa.array(whole.sigmoid().numpy(), type=pa.float32())
    return columns


def output_dir(cfg: DictConfig, cell_line: str, rbp: str, replicate: int) -> Path:
    """Output folder of one source file."""
    return Path(cfg.paths.coral_rna_fm_context_dir) / cell_line / rbp / f"rep{replicate}"


def _check_settings(cfg: DictConfig) -> None:
    context = cfg.context
    window_radius(context.slice_length)  # odd and positive, or raises
    if context.slice_length > cfg.data.length:
        raise ValueError("context.slice_length must not exceed data.length")
    if context.batch_size < 1 or context.rows_per_shard < 1:
        raise ValueError("context.batch_size and context.rows_per_shard must be positive")
    if context.autocast not in AUTOCAST_DTYPES:
        raise ValueError(f"context.autocast must be one of {list(AUTOCAST_DTYPES)}")
    if context.profile_dtype not in PROFILE_DTYPES:
        raise ValueError(f"context.profile_dtype must be one of {list(PROFILE_DTYPES)}")


def load_context_model(cfg: DictConfig) -> RNAFMCoral:
    """The trained RNA-FM CORAL variant (``cfg.context.checkpoint``) on ``cfg.model.device``."""
    device = torch.device(cfg.model.device)
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("model.device is cuda but no GPU is visible (model.device=cpu for CPU)")
    encoder = load_rna_fm(cfg.model.rna_fm, cfg.model.hidden_size, cfg.model.rna_fm_revision)
    if cfg.data.length > encoder.max_rna_length:
        raise ValueError(f"data.length exceeds the RNA-FM limit of {encoder.max_rna_length} nt")
    model = build_rna_fm_coral(
        encoder, cfg.model.protein_hidden_size, cfg.model.hidden_size, cfg.model.num_cross_layers
    )
    load_trainable_state(model, cfg.context.checkpoint)
    return model.to(device).eval()


def _sha256_lines(values: Sequence[str]) -> str:
    return hashlib.sha256("\n".join(values).encode()).hexdigest()


def _run_settings(cfg: DictConfig, provenance: dict[str, Any]) -> dict[str, Any]:
    """The settings of ``metadata.json`` that come from the config and the model."""
    return {
        "length": cfg.data.length,
        "slice_length": cfg.context.slice_length,
        "rows_per_shard": cfg.context.rows_per_shard,
        "autocast": cfg.context.autocast,
        "profile_dtype": cfg.context.profile_dtype,
        **provenance,
    }


def _refuse_other(
    folder: Path, settings: dict[str, Any], keys: Sequence[str] | None = None
) -> None:
    """Raise if ``folder`` holds a run whose saved ``keys`` (default: all) differ."""
    path = folder / "metadata.json"
    if not path.exists():
        return
    saved = json.loads(path.read_text(encoding="utf-8"))["settings"]
    names = settings.keys() | saved.keys() if keys is None else keys
    changed = sorted(name for name in names if settings.get(name) != saved.get(name))
    if changed:
        raise ValueError(
            f"{folder} holds a run with other {changed}: delete it or set another "
            "paths.coral_rna_fm_context_dir"
        )


def score_file(
    cfg: DictConfig,
    model: RNAFMCoral,
    protein_tokenizer: PreTrainedTokenizerBase,
    path: str | Path,
    provenance: dict[str, Any],
) -> Path:
    """Make the windows of one split file in memory, score them and write them shard by shard.

    Parameters
    ----------
    cfg
        Config of the ``coral_rna_fm_context`` task.
    model
        Output of :func:`load_context_model`.
    protein_tokenizer
        Tokenizer of CORAL's protein encoder (ESM-2), to check the saved protein states.
    path
        rbpkit split file.
    provenance
        Settings that identify the model (checkpoint hash, RNA-FM revision, ...); stored in
        ``metadata.json``, and a resumed run must have the same.

    Returns
    -------
    Path
        The file's output folder.
    """
    # The pipeline's dtype checks expect pandas 3 strings; the coral-rna-fm env has pandas 2.
    with pd.option_context("future.infer_string", True):
        processed = process_file(
            path,
            window_radius(cfg.data.length),
            drop_columns=list(cfg.preprocessing.drop_columns),
            splits=list(cfg.data.splits),
            validate=cfg.preprocessing.validate,
        )
    info, sites = processed.info, processed.sites
    folder = output_dir(cfg, info.cell_line, info.rbp, info.replicate)
    settings = {
        "source": str(path),
        "source_sha256": file_fingerprints([path])["sha256"].iloc[0],
        "sites": len(sites),
        "sites_sha256": _sha256_lines(sites["site_id"].tolist()),
        **_run_settings(cfg, provenance),
    }
    finished = (folder / "complete.json").exists()
    _refuse_other(folder, settings, RESULT_SETTINGS if finished else None)
    if finished:
        return folder
    protein = load_protein_states(
        cfg.paths.coral_protein_states, cfg.paths.rbp_fasta, info.rbp, protein_tokenizer
    )
    residues = protein["attention_mask"].bool() & ~protein["special_tokens_mask"].bool()
    metadata_path = folder / "metadata.json"
    if not metadata_path.exists():
        folder.mkdir(parents=True, exist_ok=True)
        metadata = {
            "settings": settings,
            "cell_line": info.cell_line,
            "rbp": info.rbp,
            "replicate": info.replicate,
            "split": info.split,
            "counts": processed.counts,
            "checks_passed": f"{sum(processed.checks.values())}/{len(processed.checks)}",
            "batch_size": cfg.context.batch_size,
            "protein_states": str(cfg.paths.coral_protein_states),
            "protein_token_ids": protein["input_ids"].tolist(),
            "protein_residue_token_positions": torch.nonzero(residues).flatten().tolist(),
            "attention_layer": "final cross-modality layer",
            "profiles": {
                "protein_to_rna_profile": "mean over protein-query residues; flattened "
                "[head, slice nucleotide]",
                "rna_to_protein_profile": "mean over nucleotide queries; flattened "
                "[head, protein residue]",
            },
            "arms": {
                "context": "slice states cut from the encoding of the whole window",
                "window": "slice encoded alone, <cls>/<eos> states left out",
                "whole_window": "all window states with <cls>/<eos> (context files, scores only)",
            },
        }
        metadata_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")

    rows_per_shard, slice_length = cfg.context.rows_per_shard, cfg.context.slice_length
    started, gpu = time.perf_counter(), torch.cuda.is_available()
    if gpu:
        torch.cuda.reset_peak_memory_stats()
    starts = slice_starts(sites["seq"], sites["clip_index"], slice_length)
    columns = [column for column in OUTPUT_COLUMNS if column in sites.columns]
    for shard_index, first in enumerate(range(0, len(sites), rows_per_shard)):
        marker = folder / "processed_shards" / f"part-{shard_index:06d}.done"
        if marker.exists():
            continue
        shard = sites.iloc[first : first + rows_per_shard]
        shard_starts = starts[first : first + rows_per_shard]
        scores = score_sites(
            model,
            shard["seq"].tolist(),
            shard_starts,
            protein,
            slice_length,
            cfg.context.batch_size,
            AUTOCAST_DTYPES[cfg.context.autocast],
        )
        rows = {column: shard[column].tolist() for column in columns}
        rows["slice_start"] = pa.array(shard_starts, type=pa.int16())
        rows["slice_clip_index"] = pa.array(
            shard["clip_index"].to_numpy() - shard_starts, type=pa.int16()
        )
        for arm in ARMS:
            _write_table(
                folder / arm / f"part-{shard_index:06d}.parquet",
                rows | arm_columns(scores, arm, cfg.context.profile_dtype),
            )
        marker.parent.mkdir(exist_ok=True)
        marker.write_text("processed\n", encoding="utf-8")
        log.info("%s %s: part-%06d (%d sites)", info.cell_line, info.rbp, shard_index, len(shard))

    summary = {
        "sites": len(sites),
        "shards": -(-len(sites) // rows_per_shard),
        "counts": processed.counts,
        "seconds": round(time.perf_counter() - started, 1),  # of the last (resumed) run
        "peak_gpu_memory_gib": round(torch.cuda.max_memory_allocated() / 2**30, 2) if gpu else None,
        "status": "complete",
    }
    (folder / "complete.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    log.info("%s %s: complete, %s", info.cell_line, info.rbp, summary)
    return folder


def _git_commit(repo: str | Path) -> str:
    command = ["git", "-C", str(repo), "rev-parse", "HEAD"]
    return subprocess.run(command, check=True, capture_output=True, text=True).stdout.strip()


def predict_context(cfg: DictConfig) -> list[Path]:
    """Score the sites of the selected source files three ways (module docstring).

    Files come from :func:`src.data.prepare.select_source_files` (``data.cell_lines``,
    ``data.split``, ``preprocessing.files``); ``context.file_index`` keeps one of them (an
    array task). Files whose folder has ``complete.json`` are skipped if their result settings
    (``RESULT_SETTINGS``) are those of the config, and refused otherwise.

    Parameters
    ----------
    cfg
        Config of the ``coral_rna_fm_context`` task.

    Returns
    -------
    list[Path]
        Output folders of the selected files.
    """
    _check_settings(cfg)
    files, issues = select_source_files(cfg)
    for (kind, detail), group in issues.groupby(["kind", "detail"], dropna=False):
        log.warning("discovery: %s, %s (%d)", kind, detail, len(group))
    index = cfg.context.file_index
    if index is not None:
        if not 0 <= index < len(files):
            raise IndexError(f"context.file_index {index} is outside the {len(files)} files")
        files = files.iloc[[index]]
    provenance = {
        "checkpoint": str(cfg.context.checkpoint),
        "checkpoint_sha256": file_fingerprints([cfg.context.checkpoint])["sha256"].iloc[0],
        "rna_fm": cfg.model.rna_fm,
        "rna_fm_revision": cfg.model.rna_fm_revision,
        "coral_commit": _git_commit(cfg.model.repo),
        "protein_encoder": cfg.model.protein_encoder,
        "versions": {name: version(name) for name in ("torch", "transformers", "multimolecule")},
    }
    folders = [output_dir(cfg, row.cell_line, row.rbp, row.replicate) for row in files.itertuples()]
    todo = []
    for row, folder in zip(files.itertuples(), folders, strict=True):
        if (folder / "complete.json").exists():
            _refuse_other(folder, _run_settings(cfg, provenance), RESULT_SETTINGS)
        else:
            todo.append(row.path)
    log.info("%d selected files, %d to score", len(files), len(todo))
    if not todo:
        return folders

    model = load_context_model(cfg)
    protein_tokenizer = AutoTokenizer.from_pretrained(cfg.model.protein_encoder)
    for path in todo:
        score_file(cfg, model, protein_tokenizer, path, provenance)
    return folders
