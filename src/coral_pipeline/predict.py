"""Score the prepared windows of one RBP with CORAL and its saved protein states.

This is a collaborator's ``predict_window_attention_profiles.py`` moved into the
package: the same tokenization, batches, model call, attention profiles, output columns and
file layout, so the results can be compared file by file.

Origin of the code below:

- ``profile_array``, ``write_shard``, ``write_skipped_shard``: the collaborator's, unchanged.
- ``score_sequences``: the inner loop of the collaborator's ``main``, unchanged logic.
- ``predict_windows``: the rest of the collaborator's ``main``. Ours: the values come from ``cfg``; the
  model and the protein states come from :mod:`src.coral_pipeline.loading` and
  :mod:`src.coral_pipeline.proteins`; the RNA token limit is the setting
  ``predict.max_rna_tokens`` instead of the encoder's ``max_position_embeddings``;
  ``metadata.json`` also records the CORAL commit and the adapter hash.

Output of one run, in ``<paths.coral_runs_dir>/<RBP>/``:

- ``part-XXXXXX.parquet``: the input columns plus ``interaction_probability`` (class 1),
  ``prediction``, ``protein_to_rna_profile`` (mean over protein residues, flattened
  ``[head, RNA token]``), ``rna_to_protein_profile`` (mean over RNA tokens, flattened
  ``[head, protein residue]``), ``rna_token_count``, ``protein_token_count``,
  ``attention_heads``. Counts and profiles exclude special tokens.
- ``skipped_overlength/part-XXXXXX.parquet``: rows above the RNA token limit, not scored.
- ``processed_shards/part-XXXXXX.done``, ``metadata.json``, ``complete.json``.
"""

from __future__ import annotations

import json
import logging
import random
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import torch
from transformers import AutoTokenizer

from src.coral_pipeline.loading import load_model, model_provenance
from src.coral_pipeline.proteins import load_protein_states

if TYPE_CHECKING:
    from omegaconf import DictConfig
    from transformers import PreTrainedTokenizerBase

    from src.coral_pipeline.model import CoralPretraining

log = logging.getLogger(__name__)

OUTPUT_COLUMNS = (
    "seq_id",
    "site_id",
    "gene_id",
    "chrom_col",
    "start_col",
    "end_col",
    "strand_col",
    "region_col",
    "RBP",
    "label",
    "seq",
    "clip_index",
    "window",
    "length",
    "cell_line",
    "replicate",
    "split",
)
MAX_TOKEN_COUNT = np.iinfo(np.int16).max  # the token count columns are int16


def profile_array(values: list[np.ndarray]) -> pa.Array:
    """Make a compact Arrow list column from variable-length float32 profiles."""
    lengths = np.fromiter((value.size for value in values), dtype=np.int64)
    offsets = np.empty(len(values) + 1, dtype=np.int64)
    offsets[0] = 0
    np.cumsum(lengths, out=offsets[1:])
    joined = np.concatenate([value.reshape(-1) for value in values]).astype(np.float32, copy=False)
    return pa.ListArray.from_arrays(pa.array(offsets), pa.array(joined, type=pa.float32()))


def write_shard(output_dir: Path, shard_index: int, rows: dict[str, list], scores: dict) -> None:
    """Write the scored rows of one shard (temporary file, then rename)."""
    path = output_dir / f"part-{shard_index:06d}.parquet"
    if path.exists():
        return
    count = len(scores["probabilities"])
    payload = dict(rows)
    payload.update(
        {
            "interaction_probability": pa.array(scores["probabilities"], type=pa.float32()),
            "prediction": pa.array(scores["predictions"], type=pa.int8()),
            "protein_to_rna_profile": profile_array(scores["protein_to_rna"]),
            "rna_to_protein_profile": profile_array(scores["rna_to_protein"]),
            "rna_token_count": pa.array(scores["rna_token_counts"], type=pa.int16()),
            "protein_token_count": pa.array(
                [scores["protein_token_count"]] * count, type=pa.int16()
            ),
            "attention_heads": pa.array([scores["attention_heads"]] * count, type=pa.int8()),
        }
    )
    temporary = path.with_suffix(".parquet.tmp")
    pq.write_table(pa.table(payload), temporary, compression="zstd")
    temporary.replace(path)


def write_skipped_shard(
    output_dir: Path,
    shard_index: int,
    rows: dict[str, list],
    token_counts: list[int],
    max_rna_tokens: int,
) -> None:
    """Record source rows skipped because they exceed the RNA token limit."""
    skip_dir = output_dir / "skipped_overlength"
    skip_dir.mkdir(exist_ok=True)
    path = skip_dir / f"part-{shard_index:06d}.parquet"
    if path.exists():
        return
    payload = dict(rows)
    count = len(token_counts)
    payload.update(
        {
            "rna_token_count": pa.array(token_counts, type=pa.int16()),
            # the collaborator's column names, kept for comparison; the limit is predict.max_rna_tokens.
            "max_position_embeddings": pa.array([max_rna_tokens] * count, type=pa.int16()),
            "skip_reason": pa.array(["rna_token_count_exceeds_max_position_embeddings"] * count),
        }
    )
    temporary = path.with_suffix(".parquet.tmp")
    pq.write_table(pa.table(payload), temporary, compression="zstd")
    temporary.replace(path)


def score_sequences(
    model: CoralPretraining,
    rna_tokenizer: PreTrainedTokenizerBase,
    sequences: list[str],
    protein: dict[str, torch.Tensor],
    batch_size: int,
    max_rna_tokens: int | None = None,
) -> dict[str, Any]:
    """Score RNA sequences against one protein given by its saved encoder states.

    Parameters
    ----------
    model
        Loaded CORAL model (:func:`src.coral_pipeline.loading.load_model`).
    rna_tokenizer
        Tokenizer of CORAL's RNA encoder (DNABERT-2).
    sequences
        RNA sequences as DNA letters.
    protein
        Output of :func:`src.coral_pipeline.proteins.load_protein_states`.
    batch_size
        Sequences per model call, padded to the longest of the batch.
    max_rna_tokens
        Sequences with more RNA tokens (special tokens included) are not scored. ``None``
        scores every sequence.

    Returns
    -------
    dict
        ``kept`` and ``skipped``: indices into ``sequences``; ``skipped_token_counts``; and for
        the kept sequences, in order, ``probabilities`` (class 1), ``predictions``,
        ``protein_to_rna`` (arrays ``[heads, rna_tokens]``), ``rna_to_protein`` (arrays
        ``[heads, protein_residues]``) and ``rna_token_counts``; ``protein_token_count`` and
        ``attention_heads``. Profiles and counts exclude special tokens; profiles are from the
        last cross-attention layer.
    """
    device = next(model.parameters()).device
    protein_valid = protein["attention_mask"].bool() & ~protein["special_tokens_mask"].bool()
    protein_positions = torch.nonzero(protein_valid, as_tuple=False).flatten().to(device)
    if not len(protein_positions):
        raise ValueError("protein has no non-special tokens")
    protein_mask = protein["attention_mask"].unsqueeze(0).to(device)
    protein_state = protein["last_hidden_state"].to(device)
    scores: dict[str, Any] = {
        "kept": [],
        "skipped": [],
        "skipped_token_counts": [],
        "probabilities": [],
        "predictions": [],
        "protein_to_rna": [],
        "rna_to_protein": [],
        "rna_token_counts": [],
        "protein_token_count": len(protein_positions),
        "attention_heads": model.config.num_attention_heads,
    }

    with torch.inference_mode():
        for start in range(0, len(sequences), batch_size):
            encoded = rna_tokenizer(
                sequences[start : start + batch_size],
                padding=True,
                truncation=False,
                return_tensors="pt",
                return_special_tokens_mask=True,
            )
            token_counts = encoded["attention_mask"].sum(dim=1)
            too_long = (
                torch.zeros_like(token_counts, dtype=torch.bool)
                if max_rna_tokens is None
                else token_counts > max_rna_tokens
            )
            valid_rows = torch.nonzero(~too_long, as_tuple=False).flatten()
            invalid_rows = torch.nonzero(too_long, as_tuple=False).flatten()
            scores["skipped"].extend(start + int(index) for index in invalid_rows.tolist())
            scores["skipped_token_counts"].extend(
                int(token_counts[index]) for index in invalid_rows.tolist()
            )
            if not len(valid_rows):
                continue

            rna_mask = encoded["attention_mask"].index_select(0, valid_rows).to(device)
            rna_batch = {
                "input_ids": encoded["input_ids"].index_select(0, valid_rows).to(device),
                "attention_mask": rna_mask,
            }
            special_tokens_mask = encoded["special_tokens_mask"].index_select(0, valid_rows)
            rows = len(valid_rows)
            prediction, probabilities, cross, _ = model(
                rna_batch,
                {"attention_mask": protein_mask.expand(rows, -1)},
                output_attentions=True,
                protein_hidden_states=protein_state.unsqueeze(0).expand(rows, -1, -1),
            )
            rna_to_protein, protein_to_rna = cross
            rna_to_protein = rna_to_protein[:, -1]
            protein_to_rna = protein_to_rna[:, -1]
            for row in range(rows):
                valid_rna = rna_mask[row].cpu().bool() & ~special_tokens_mask[row].bool()
                rna_positions = torch.nonzero(valid_rna, as_tuple=False).flatten().to(device)
                r2p = (
                    rna_to_protein[row]
                    .index_select(1, rna_positions)
                    .index_select(2, protein_positions)
                )
                p2r = (
                    protein_to_rna[row]
                    .index_select(1, protein_positions)
                    .index_select(2, rna_positions)
                )
                scores["rna_to_protein"].append(r2p.mean(dim=1).float().cpu().numpy())
                scores["protein_to_rna"].append(p2r.mean(dim=1).float().cpu().numpy())
                scores["probabilities"].append(float(probabilities[row, 1].cpu()))
                scores["predictions"].append(int(prediction[row].cpu()))
                scores["rna_token_counts"].append(len(rna_positions))
                scores["kept"].append(start + int(valid_rows[row]))
    return scores


def predict_windows(cfg: DictConfig) -> Path:
    """Score the windows of ``cfg.predict.rbp`` and write them shard by shard.

    Reads ``<paths.rbp_sequences_dir>/<RBP>/<data.split>.parquet`` and writes to
    ``<paths.coral_runs_dir>/<RBP>/`` (see the module docstring). A run that was interrupted
    continues after its last finished shard; a finished run returns at once.

    Parameters
    ----------
    cfg
        Config of the ``coral`` task (``conf/coral.yaml``).

    Returns
    -------
    Path
        The output folder of the RBP.
    """
    rbp, batch_size, rows_per_shard = (
        cfg.predict.rbp,
        cfg.predict.batch_size,
        cfg.predict.rows_per_shard,
    )
    max_rna_tokens = cfg.predict.max_rna_tokens
    if batch_size < 1 or rows_per_shard < 1:
        raise ValueError("batch and shard sizes must be positive")
    if max_rna_tokens is not None and not 1 <= max_rna_tokens <= MAX_TOKEN_COUNT:
        raise ValueError(f"predict.max_rna_tokens must be null or in 1..{MAX_TOKEN_COUNT}")
    torch.manual_seed(cfg.predict.seed)
    np.random.seed(cfg.predict.seed)
    random.seed(cfg.predict.seed)

    source = Path(cfg.paths.rbp_sequences_dir) / rbp / f"{cfg.data.split}.parquet"
    output_dir = Path(cfg.paths.coral_runs_dir) / rbp
    output_dir.mkdir(parents=True, exist_ok=True)
    complete = output_dir / "complete.json"
    if complete.exists():
        log.info("%s: already complete in %s", rbp, output_dir)
        return output_dir

    rna_tokenizer = AutoTokenizer.from_pretrained(cfg.model.rna_encoder, trust_remote_code=True)
    protein_tokenizer = AutoTokenizer.from_pretrained(cfg.model.protein_encoder)
    protein = load_protein_states(
        cfg.paths.coral_protein_states, cfg.paths.rbp_fasta, rbp, protein_tokenizer
    )
    residues = protein["attention_mask"].bool() & ~protein["special_tokens_mask"].bool()

    model = load_model(
        cfg.model.repo,
        cfg.model.checkpoint,
        cfg.model.rna_encoder,
        cfg.model.protein_encoder,
        cfg.model.device,
    )
    metadata_path = output_dir / "metadata.json"
    if not metadata_path.exists():
        metadata = {
            "rbp": rbp,
            "source_parquet": str(source),
            "weights": str(cfg.model.checkpoint),
            "rna_encoder": str(cfg.model.rna_encoder),
            "protein_encoder": str(cfg.model.protein_encoder),
            "protein_embedding_cache": str(cfg.paths.coral_protein_states),
            "rna_max_position_embeddings": max_rna_tokens,
            "protein_token_ids": protein["input_ids"].tolist(),
            "protein_residue_token_positions": torch.nonzero(residues).flatten().tolist(),
            "attention_layer": "final cross-modality layer",
            "attention_heads": model.config.num_attention_heads,
            "profiles": {
                "protein_to_rna_profile": "mean over protein-query residues; flattened [head, RNA token]",
                "rna_to_protein_profile": "mean over RNA-query tokens; flattened [head, protein residue]",
            },
            "dtype": "float32",
            # ours: the limit is a setting, and the code and weights are identified
            "max_rna_tokens": max_rna_tokens,
            **model_provenance(cfg.model.repo, cfg.model.checkpoint),
        }
        metadata_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")

    parquet = pq.ParquetFile(source)
    columns = [column for column in OUTPUT_COLUMNS if column in parquet.schema_arrow.names]
    if not {"seq", "RBP"}.issubset(columns):
        raise ValueError(
            f"{source} lacks required columns: {sorted({'seq', 'RBP'} - set(columns))}"
        )

    for shard_index, batch in enumerate(
        parquet.iter_batches(batch_size=rows_per_shard, columns=columns)
    ):
        processed_marker = output_dir / "processed_shards" / f"part-{shard_index:06d}.done"
        if processed_marker.exists():
            continue
        rows = batch.to_pydict()
        if any(value != rbp for value in rows["RBP"]):
            raise ValueError(f"{source} contains an RBP other than {rbp}")
        scores = score_sequences(
            model, rna_tokenizer, rows["seq"], protein, batch_size, max_rna_tokens
        )
        if scores["kept"]:
            kept_rows = {
                column: [values[index] for index in scores["kept"]]
                for column, values in rows.items()
            }
            write_shard(output_dir, shard_index, kept_rows, scores)
        if scores["skipped"]:
            skipped_rows = {
                column: [values[index] for index in scores["skipped"]]
                for column, values in rows.items()
            }
            write_skipped_shard(
                output_dir,
                shard_index,
                skipped_rows,
                scores["skipped_token_counts"],
                max_rna_tokens,
            )
        processed_marker.parent.mkdir(exist_ok=True)
        processed_marker.write_text("processed\n", encoding="utf-8")
        log.info(
            "%s: wrote part-%06d (%d scored; %d over-length skipped)",
            rbp,
            shard_index,
            len(scores["kept"]),
            len(scores["skipped"]),
        )

    skipped_total = sum(
        pq.ParquetFile(path).metadata.num_rows
        for path in (output_dir / "skipped_overlength").glob("part-*.parquet")
    )
    summary = {
        "rbp": rbp,
        "source_rows": parquet.metadata.num_rows,
        "scored_rows": parquet.metadata.num_rows - skipped_total,
        "skipped_overlength_rows": skipped_total,
        "rna_max_position_embeddings": max_rna_tokens,
        "status": "complete",
    }
    complete.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    log.info("%s: complete (%d windows)", rbp, parquet.metadata.num_rows)
    return output_dir
