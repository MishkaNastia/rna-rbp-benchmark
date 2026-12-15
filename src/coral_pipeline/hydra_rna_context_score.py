"""Scoring of the HydraRNA context experiments: CORAL's head on the saved 201-nt slices.

:mod:`src.coral_pipeline.hydra_rna_context` writes the inputs and
``scripts/encode_hydra_rna_context.py`` (HydraRNA environment) the slice stores: per condition,
the states of each site's ``context.slice_length`` nucleotides, cut from HydraRNA's encoding of
that condition's input, without ``<s>``/``</s>``. Here the trained HydraRNA CORAL variant
(``context.checkpoint``, frozen) projects them (1,024 -> 768) and its cross-attention, pooling
and classifier score them against the saved protein states of the file's RBP, with a mask of
ones over the nucleotides, in float32, as :func:`src.coral_pipeline.rna_fm_context.head_scores`
does for the RNA-FM context run.

Output per source file, in
``<paths.coral_hydra_rna_context_dir>/<experiment>/<cell_line>/<RBP>/rep<N>/``: one folder per
condition with ``part-XXXXXX.parquet`` (the site columns, the slice, the input it was cut from,
``bfloat16_fallback``, true if HydraRNA encoded the input in bfloat16 because float16
overflowed, the scores and the last-layer attention profiles of every head), ``metadata.json`` and, last,
``complete.json``. A finished folder is reused only if its settings equal the config's, and
refused otherwise.

Importing this module imports ``coral``: call
:func:`src.coral_pipeline.loading.add_coral_repo` first.
"""

from __future__ import annotations

import json
import logging
import time
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
import pyarrow as pa
import torch
from transformers import AutoTokenizer

from src.coral_pipeline.hydra_rna import RNAStateStore, build_hydra_rna_coral
from src.coral_pipeline.hydra_rna_context import (
    experiment_settings,
    inputs_dir,
    output_dir,
    states_dir,
    unit_name,
)
from src.coral_pipeline.proteins import load_protein_states
from src.coral_pipeline.rna_fm_context import (
    PROFILE_DTYPES,
    _git_commit,
    _refuse_other,
    _write_table,
    arm_columns,
    head_scores,
)
from src.coral_pipeline.train_rna_fm import load_trainable_state
from src.data.pipeline import file_fingerprints

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from omegaconf import DictConfig
    from transformers import PreTrainedTokenizerBase

    from src.coral_pipeline.rna_fm import RNAFMCoral

log = logging.getLogger(__name__)

#: Site columns written beside the scores (from ``sites.parquet`` and the slice table).
SITE_COLUMNS = [
    "site_id",
    "cell_line",
    "RBP",
    "replicate",
    "gene_id",
    "region_col",
    "label",
    "pos_col",
    "clip_index",
    "gene_length",
    "centre_base",
    "centred",
    "nearest_positive",
    "slice_id",
    "slice_start",
]
#: Settings that decide the scores: a finished folder is reused only if they are equal.
RESULT_SETTINGS = (
    "experiment",
    "condition_lengths",
    "slice_length",
    "profile_dtype",
    "checkpoint_sha256",
    "protein_encoder",
    "hydra_rna_checkpoint",
)
ROWS_PER_PART = 4096


def load_context_model(cfg: DictConfig) -> RNAFMCoral:
    """The trained HydraRNA CORAL variant (``context.checkpoint``) on ``model.device``, eval mode."""
    device = torch.device(cfg.model.device)
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("model.device is cuda but no GPU is visible (model.device=cpu for CPU)")
    model = build_hydra_rna_coral(
        cfg.model.rna_hidden_size,
        cfg.model.protein_hidden_size,
        cfg.model.hidden_size,
        cfg.model.num_cross_layers,
    )
    load_trainable_state(model, cfg.context.checkpoint)
    return model.to(device).eval()


def open_stores(
    folder: Path, conditions: Sequence[str], checkpoint: str, slice_length: int
) -> dict[str, RNAStateStore]:
    """The slice store of each condition, checked against the HydraRNA checkpoint and length."""
    stores = {}
    for condition in conditions:
        store = RNAStateStore(folder / condition, use_special_tokens=False)
        model = store.model
        expected = {"checkpoint": str(checkpoint), "slice_length": slice_length}
        different = {k: model.get(k) for k, v in expected.items() if model.get(k) != v}
        if different or model.get("keep_special_tokens"):
            raise ValueError(f"{folder / condition} was made with {model}, expected {expected}")
        if "encoding" not in store.manifest:  # written only after the last batch
            raise ValueError(f"{folder / condition} is unfinished (no encoding summary)")
        stores[condition] = store
    return stores


def slice_sequences(sites: pd.DataFrame, genes: Mapping[str, str], slice_length: int) -> list[str]:
    """The ``slice_length`` nucleotides of each site, cut from its gene at ``slice_start``."""
    return [
        genes[g][s : s + slice_length]
        for g, s in zip(sites["gene_id"], sites["slice_start"], strict=True)
    ]


def identical_slices(
    slices: pd.DataFrame,
    genes: Mapping[str, str],
    stores: Mapping[str, RNAStateStore],
    slice_length: int,
) -> dict[str, dict[str, Any]]:
    """Slices with equal nucleotides but other source coordinates: were their states kept apart?

    States are keyed by ``state_id`` (gene, input span, slice start), never by sequence. For
    each condition, every group of distinct ``state_id`` whose 201 nt are equal (e.g. the same
    genomic stretch in two overlapping genes, or repeats) is read back. A window condition
    encodes the same nucleotides in each, so its states should agree; a context condition
    encodes other surroundings, so its states should differ.

    Returns
    -------
    dict
        Per condition: ``groups``, ``slices`` in them, ``identical_groups`` (states exactly
        equal) and the smallest and largest within-group maximum absolute difference.
    """
    report = {}
    for condition, rows in slices.groupby("condition", sort=False):
        rows = rows.drop_duplicates("state_id")
        sequence = pd.Series(slice_sequences(rows, genes, slice_length), index=rows.index)
        repeated = rows.assign(sequence=sequence).groupby("sequence").filter(lambda g: len(g) > 1)
        gaps = []
        for _, group in repeated.groupby("sequence"):
            states = [
                stores[condition].state(state_id, group["sequence"].iat[0])
                for state_id in group["state_id"]
            ]
            gaps.append(max((s - states[0]).abs().max().item() for s in states[1:]))
        gaps = np.asarray(gaps)
        report[condition] = {
            "groups": len(gaps),
            "slices": len(repeated),
            "identical_groups": int((gaps == 0).sum()),
            "min_max_abs_difference": float(gaps.min()) if len(gaps) else None,
            "max_max_abs_difference": float(gaps.max()) if len(gaps) else None,
        }
    return report


def score_unit(
    cfg: DictConfig,
    model: RNAFMCoral,
    protein_tokenizer: PreTrainedTokenizerBase,
    sites: pd.DataFrame,
    slices: pd.DataFrame,
    genes: Mapping[str, str],
    stores: Mapping[str, RNAStateStore],
    settings: dict[str, Any],
) -> Path:
    """Score one source file's eligible sites in every condition and write them.

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna_context`` task.
    model
        Output of :func:`load_context_model`.
    protein_tokenizer
        Tokenizer of CORAL's protein encoder (ESM-2), to check the saved protein states.
    sites
        The file's eligible rows of ``sites.parquet``.
    slices
        Slice table rows (``condition``, ``slice_id``, ``state_id``, ``input_start``,
        ``input_length``) covering these sites.
    genes
        ``gene_id`` to sequence.
    stores
        Slice store per condition (:func:`open_stores`).
    settings
        Settings of the run (``RESULT_SETTINGS`` and provenance), saved in ``metadata.json``.

    Returns
    -------
    Path
        The file's prediction folder.
    """
    cell_line, rbp, replicate = (sites[k].iat[0] for k in ("cell_line", "RBP", "replicate"))
    folder = output_dir(cfg, cell_line, rbp, int(replicate))
    unit_settings = {**settings, "sites": len(sites)}
    finished = (folder / "complete.json").exists()
    _refuse_other(folder, unit_settings, RESULT_SETTINGS)
    if finished:
        return folder
    device = next(model.parameters()).device
    protein = load_protein_states(
        cfg.paths.coral_protein_states, cfg.paths.rbp_fasta, rbp, protein_tokenizer
    )
    residues = protein["attention_mask"].bool() & ~protein["special_tokens_mask"].bool()
    positions = torch.nonzero(residues).flatten()
    slice_length, batch_size = int(cfg.context.slice_length), int(cfg.context.batch_size)
    sequences = slice_sequences(sites, genes, slice_length)
    started = time.perf_counter()
    for condition, store in stores.items():
        chosen = slices.loc[slices["condition"] == condition]
        chosen = chosen.set_index("slice_id")[["state_id", "input_start", "input_length"]]
        info = chosen.reindex(sites["slice_id"])
        if info["state_id"].isna().any():
            raise ValueError(f"{cell_line} {rbp} {condition}: a site has no slice")
        fallback = set(store.manifest.get("encoding", {}).get("bfloat16_fallback", []))
        info["bfloat16_fallback"] = info["state_id"].str.rsplit(":", n=1).str[0].isin(fallback)
        scores: dict[str, list[torch.Tensor]] = {
            f"{condition}_{k}": [] for k in ("margin", "protein_to_rna", "rna_to_protein")
        }
        with torch.inference_mode():
            for first in range(0, len(sites), batch_size):
                ids = info["state_id"].iloc[first : first + batch_size]
                states = torch.stack(
                    [
                        store.state(state_id, sequence)
                        for state_id, sequence in zip(
                            ids, sequences[first : first + batch_size], strict=True
                        )
                    ]
                ).to(device)
                rows = len(ids)
                ones = torch.ones(rows, slice_length, dtype=torch.long, device=device)
                margin, protein_to_rna, rna_to_protein = head_scores(
                    model,
                    model.rna_encoder(states, ones),
                    protein["attention_mask"].to(device).unsqueeze(0).expand(rows, -1),
                    protein["last_hidden_state"].to(device).unsqueeze(0).expand(rows, -1, -1),
                    positions.to(device),
                )
                for key, value in zip(
                    ("margin", "protein_to_rna", "rna_to_protein"),
                    (margin, protein_to_rna, rna_to_protein),
                    strict=True,
                ):
                    scores[f"{condition}_{key}"].append(value)
        arrays = {key: torch.cat(values).numpy() for key, values in scores.items()}
        for part, first in enumerate(range(0, len(sites), ROWS_PER_PART)):
            rows = slice(first, first + ROWS_PER_PART)
            columns = {column: sites[column].iloc[rows].tolist() for column in SITE_COLUMNS}
            columns |= {
                "slice_seq": sequences[rows],
                "state_id": info["state_id"].iloc[rows].tolist(),
                "input_start": pa.array(info["input_start"].iloc[rows], type=pa.int64()),
                "input_length": pa.array(info["input_length"].iloc[rows], type=pa.int64()),
                "bfloat16_fallback": info["bfloat16_fallback"].iloc[rows].tolist(),
            }
            part_scores = {key: value[rows] for key, value in arrays.items()}
            columns |= arm_columns(part_scores, condition, cfg.context.profile_dtype)
            _write_table(folder / condition / f"part-{part:06d}.parquet", columns)
    metadata = {
        "settings": unit_settings,
        "cell_line": cell_line,
        "rbp": rbp,
        "replicate": int(replicate),
        "positives": int(sites["label"].sum()),
        "conditions": list(stores),
        "protein_token_ids": protein["input_ids"].tolist(),
        "protein_residue_token_positions": positions.tolist(),
        "attention_layer": "final cross-modality layer",
        "profiles": {
            "protein_to_rna_profile": "mean over protein-query residues; flattened "
            "[head, slice nucleotide]",
            "rna_to_protein_profile": "mean over nucleotide queries; flattened "
            "[head, protein residue]",
        },
    }
    (folder / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    summary = {"sites": len(sites), "seconds": round(time.perf_counter() - started, 2)}
    (folder / "complete.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    log.info("%s %s: %d sites scored in %s", cell_line, rbp, len(sites), list(stores))
    return folder


def score_context(cfg: DictConfig) -> list[Path]:
    """Score the eligible sites of ``context.experiment`` (all files, or ``context.file_index``).

    Reads the inputs (``sites.parquet``, ``genes.csv``, ``slices.csv`` or the file's
    ``slices/<unit>.csv``), the slice stores (:func:`states_dir`) and writes one prediction
    folder per source file. Also writes ``identical_slices.json`` beside the stores
    (:func:`identical_slices`).

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna_context`` task.

    Returns
    -------
    list[Path]
        The prediction folders.
    """
    experiment = experiment_settings(cfg)
    if cfg.context.profile_dtype not in PROFILE_DTYPES:
        raise ValueError(f"context.profile_dtype must be one of {list(PROFILE_DTYPES)}")
    inputs = inputs_dir(cfg)
    summary = json.loads((inputs / "summary.json").read_text(encoding="utf-8"))
    if summary["experiment"] != experiment:
        raise ValueError(f"{inputs} holds the inputs of {summary['experiment']}, not {experiment}")
    coverage = pd.read_csv(inputs / "coverage.csv")
    units = [unit_name(row) for row in coverage.to_dict("records")]
    index = cfg.context.file_index
    if index is not None and not 0 <= index < len(units):
        raise IndexError(f"context.file_index {index} is outside the {len(units)} files")
    chosen = units if index is None else [units[index]]
    slices = pd.read_csv(inputs / ("slices.csv" if index is None else f"slices/{chosen[0]}.csv"))
    sites = pd.read_parquet(inputs / "sites.parquet")
    sites = sites.loc[sites["eligible"]]
    sites = sites.loc[
        (sites["cell_line"] + "_" + sites["RBP"] + "_rep" + sites["replicate"].astype(str)).isin(
            chosen
        )
    ]
    genes = pd.read_csv(inputs / "genes.csv", usecols=["gene_id", "sequence"])
    genes = (
        genes.loc[genes["gene_id"].isin(sites["gene_id"])]
        .set_index("gene_id")["sequence"]
        .to_dict()
    )
    folder = states_dir(cfg, None if index is None else chosen[0])
    stores = open_stores(
        folder, list(experiment["conditions"]), cfg.model.checkpoint, int(cfg.context.slice_length)
    )
    check = identical_slices(slices, genes, stores, int(cfg.context.slice_length))
    (folder / "identical_slices.json").write_text(json.dumps(check, indent=2) + "\n")
    log.info("equal slices from other coordinates: %s", check)
    settings = {
        "experiment": experiment["name"],
        "condition_lengths": experiment["conditions"],
        "slice_length": int(cfg.context.slice_length),
        "profile_dtype": cfg.context.profile_dtype,
        "checkpoint": str(cfg.context.checkpoint),
        "checkpoint_sha256": file_fingerprints([cfg.context.checkpoint])["sha256"].iloc[0],
        "protein_encoder": cfg.model.protein_encoder,
        "protein_states": str(cfg.paths.coral_protein_states),
        "hydra_rna_checkpoint": str(cfg.model.checkpoint),
        "stores": {name: store.manifest["input"] for name, store in stores.items()},
        "coral_commit": _git_commit(cfg.model.coral_repo),
        "versions": {name: version(name) for name in ("torch", "transformers")},
    }
    model = load_context_model(cfg)
    tokenizer = AutoTokenizer.from_pretrained(cfg.model.protein_encoder)
    folders = []
    for _, frame in sites.groupby(["cell_line", "RBP", "replicate"], sort=False):
        folders.append(score_unit(cfg, model, tokenizer, frame, slices, genes, stores, settings))
    return folders
