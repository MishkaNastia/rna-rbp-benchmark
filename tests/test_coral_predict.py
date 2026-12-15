"""Scoring windows with CORAL and saved protein states (CORAL environment, real weights)."""

import json
import random

import pytest

from src.config import load_config

pytestmark = pytest.mark.coral

RBP = "QKI"
HEADS = 12
ORIGINAL_RUN_LIMIT = 512  # RNA tokens, the limit of the collaborator's runs
SEQUENCES = [
    "ACGTACGGTTAGCTAGGCTAACGTTAGCACTAAC" * 5,
    "ACTAACGGATTCAGGCTTAA",
    "TTGACCGGATACTAACCGATGCATGCA" * 3,
]


@pytest.fixture(scope="module")
def setup():
    """Config, loaded model, RNA tokenizer and the saved QKI states."""
    pytest.importorskip("torch")
    from transformers import AutoTokenizer

    from src.coral_pipeline.loading import add_coral_repo, load_model

    cfg = load_config("coral", [f"predict.rbp={RBP}", "model.device=cpu"])
    add_coral_repo(cfg.model.repo)
    from src.coral_pipeline.proteins import load_protein_states

    model = load_model(
        cfg.model.repo, cfg.model.checkpoint, cfg.model.rna_encoder, cfg.model.protein_encoder
    )
    rna_tokenizer = AutoTokenizer.from_pretrained(cfg.model.rna_encoder, trust_remote_code=True)
    protein_tokenizer = AutoTokenizer.from_pretrained(cfg.model.protein_encoder)
    protein = load_protein_states(
        cfg.paths.coral_protein_states, cfg.paths.rbp_fasta, RBP, protein_tokenizer
    )
    return cfg, model, rna_tokenizer, protein


def test_scores_equal_a_direct_model_call(setup) -> None:
    import torch

    from src.coral_pipeline.predict import score_sequences

    _, model, rna_tokenizer, protein = setup
    scores = score_sequences(model, rna_tokenizer, SEQUENCES, protein, batch_size=2)
    assert scores["kept"] == [0, 1, 2]
    assert scores["skipped"] == []
    residues = len(protein["input_ids"]) - 2
    assert scores["protein_token_count"] == residues
    assert scores["attention_heads"] == HEADS
    protein_batch = {key: protein[key].unsqueeze(0) for key in ("input_ids", "attention_mask")}
    for row, sequence in enumerate(SEQUENCES):
        rna = rna_tokenizer(sequence, return_tensors="pt")
        rna_batch = {"input_ids": rna["input_ids"], "attention_mask": rna["attention_mask"]}
        with torch.no_grad():  # one sequence, no padding, protein encoded on the fly
            prediction, probabilities = model(rna_batch, protein_batch)
        assert scores["probabilities"][row] == pytest.approx(probabilities[0, 1].item(), abs=1e-5)
        assert scores["predictions"][row] == prediction[0].item()
        rna_tokens = rna["input_ids"].shape[1] - 2
        assert scores["rna_token_counts"][row] == rna_tokens
        assert scores["protein_to_rna"][row].shape == (HEADS, rna_tokens)
        assert scores["rna_to_protein"][row].shape == (HEADS, residues)
        # each head's attention over the residues sums to at most 1 (special tokens dropped)
        assert scores["rna_to_protein"][row].sum(axis=1).max() <= 1 + 1e-5


def test_token_limit_is_a_setting_not_a_model_limit(setup) -> None:
    from src.coral_pipeline.predict import score_sequences

    _, model, rna_tokenizer, protein = setup
    long_sequence = "".join(random.Random(0).choices("ACGT", k=3500))
    sequences = [SEQUENCES[1], long_sequence]
    long_tokens = len(rna_tokenizer(long_sequence)["input_ids"])
    assert long_tokens > ORIGINAL_RUN_LIMIT

    limited = score_sequences(model, rna_tokenizer, sequences, protein, 2, ORIGINAL_RUN_LIMIT)
    assert limited["kept"] == [0]
    assert limited["skipped"] == [1]
    assert limited["skipped_token_counts"] == [long_tokens]
    assert len(limited["probabilities"]) == 1

    unlimited = score_sequences(model, rna_tokenizer, sequences, protein, 2, None)
    assert unlimited["kept"] == [0, 1]
    assert unlimited["rna_token_counts"][1] == long_tokens - 2
    assert 0 <= unlimited["probabilities"][1] <= 1
    assert unlimited["probabilities"][0] == pytest.approx(limited["probabilities"][0], abs=1e-5)


def test_first_windows_equal_the_collaborators_saved_results(setup) -> None:
    """Our scores of real L201 QKI windows against the collaborator's finished run (read only)."""
    import numpy as np
    import pyarrow.parquet as pq

    from src.coral_pipeline.predict import score_sequences

    cfg, model, rna_tokenizer, protein = setup
    rows = 16
    saved = pq.ParquetFile(f"{cfg.paths.coral_attention_dir}/{RBP}/part-000000.parquet")
    saved = next(saved.iter_batches(batch_size=rows)).to_pydict()
    scores = score_sequences(model, rna_tokenizer, saved["seq"], protein, 4, ORIGINAL_RUN_LIMIT)
    assert scores["kept"] == list(range(rows))
    probability_gap = np.abs(
        np.array(scores["probabilities"]) - np.array(saved["interaction_probability"])
    ).max()
    profile_gap = max(
        np.abs(ours.reshape(-1) - np.array(theirs)).max()
        for key in ("protein_to_rna", "rna_to_protein")
        for ours, theirs in zip(scores[key], saved[f"{key}_profile"], strict=True)
    )
    print(f"max |ours - theirs|: probability {probability_gap:.2e}, profile {profile_gap:.2e}")
    assert scores["predictions"] == saved["prediction"]
    assert scores["rna_token_counts"] == saved["rna_token_count"]
    assert probability_gap < 1e-4
    assert profile_gap < 1e-4


def test_predict_windows_writes_shards_and_resumes(setup, tmp_path) -> None:
    import pyarrow as pa
    import pyarrow.parquet as pq

    from src.coral_pipeline.predict import OUTPUT_COLUMNS, predict_windows

    cfg, _, _, _ = setup
    rows, rows_per_shard = 10, 4
    real = pq.ParquetFile(f"{cfg.paths.rbp_sequences_dir}/{RBP}/{cfg.data.split}.parquet")
    table = pa.Table.from_batches([next(real.iter_batches(batch_size=rows))])
    long_sequence = "".join(random.Random(0).choices("ACGT", k=3500))
    sequences = table["seq"].to_pylist()
    sequences[5] = long_sequence  # one window above the token limit
    table = table.set_column(table.schema.get_field_index("seq"), "seq", pa.array(sequences))
    (tmp_path / "in" / RBP).mkdir(parents=True)
    pq.write_table(table, tmp_path / "in" / RBP / f"{cfg.data.split}.parquet")
    run_cfg = load_config(
        "coral",
        [
            f"predict.rbp={RBP}",
            "model.device=cpu",
            f"predict.rows_per_shard={rows_per_shard}",
            f"paths.rbp_sequences_dir={tmp_path}/in",
            f"paths.coral_runs_dir={tmp_path}/out",
        ],
    )

    output_dir = predict_windows(run_cfg)

    assert output_dir == tmp_path / "out" / RBP
    parts = sorted(output_dir.glob("part-*.parquet"))
    assert [part.name for part in parts] == [f"part-{index:06d}.parquet" for index in range(3)]
    scored = pa.concat_tables(pq.read_table(part) for part in parts)
    assert scored.num_rows == rows - 1
    kept_columns = [column for column in OUTPUT_COLUMNS if column in table.column_names]
    assert (
        scored.column_names[: len(kept_columns)] == kept_columns
    )  # the collaborator's column order
    types = {field.name: str(field.type) for field in scored.schema}
    assert types["interaction_probability"] == "float"
    assert types["prediction"] == "int8"
    for profile in ("protein_to_rna_profile", "rna_to_protein_profile"):
        assert scored.schema.field(profile).type.value_type == pa.float32()
    assert types["rna_token_count"] == types["protein_token_count"] == "int16"
    first = scored.slice(0, 1).to_pydict()
    assert len(first["protein_to_rna_profile"][0]) == HEADS * first["rna_token_count"][0]
    assert len(first["rna_to_protein_profile"][0]) == HEADS * first["protein_token_count"][0]
    skipped = pq.read_table(output_dir / "skipped_overlength" / "part-000001.parquet")
    assert skipped["seq"].to_pylist() == [long_sequence]
    assert skipped["max_position_embeddings"].to_pylist() == [ORIGINAL_RUN_LIMIT]
    complete = json.loads((output_dir / "complete.json").read_text())
    assert complete["source_rows"] == rows
    assert complete["scored_rows"] == rows - 1
    assert complete["skipped_overlength_rows"] == 1
    metadata = json.loads((output_dir / "metadata.json").read_text())
    assert metadata["max_rna_tokens"] == ORIGINAL_RUN_LIMIT
    assert len(metadata["coral_commit"]) == len(metadata["adapter_sha256"]) - 24

    modified = {part: part.stat().st_mtime_ns for part in parts}
    assert predict_windows(run_cfg) == output_dir  # finished run: nothing is rewritten
    assert {part: part.stat().st_mtime_ns for part in parts} == modified


def test_bad_settings_are_refused_before_loading(tmp_path) -> None:
    from src.coral_pipeline.loading import add_coral_repo

    cfg = load_config("coral", [f"predict.rbp={RBP}", "predict.max_rna_tokens=40000"])
    add_coral_repo(cfg.model.repo)
    from src.coral_pipeline.predict import predict_windows

    with pytest.raises(ValueError, match="max_rna_tokens"):
        predict_windows(cfg)
