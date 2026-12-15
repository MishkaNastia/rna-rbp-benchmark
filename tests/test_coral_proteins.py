    """Reader of the saved CORAL protein states (needs the CORAL environment, no model weights)."""

import hashlib

import pytest

from src.config import load_config

pytestmark = pytest.mark.coral

QKI_TOKENS, HIDDEN = 343, 640
SEQUENCE = "MKVLAAGIW"


@pytest.fixture(scope="module")
def cfg():
    from src.coral_pipeline.loading import add_coral_repo

    cfg = load_config("coral")
    add_coral_repo(cfg.model.repo)
    return cfg


@pytest.fixture(scope="module")
def protein_tokenizer(cfg):
    from transformers import AutoTokenizer
    
    return AutoTokenizer.from_pretrained(cfg.model.protein_encoder)


def test_qki_states_are_returned_with_their_tokens(cfg, protein_tokenizer) -> None:
    from src.coral_pipeline.proteins import load_protein_states

    protein = load_protein_states(
        cfg.paths.coral_protein_states, cfg.paths.rbp_fasta, "QKI", protein_tokenizer
    )
    assert tuple(protein["last_hidden_state"].shape) == (QKI_TOKENS, HIDDEN)
    for key in ("input_ids", "attention_mask", "special_tokens_mask"):
        assert tuple(protein[key].shape) == (QKI_TOKENS,)
    assert protein["attention_mask"].all()
    assert protein["special_tokens_mask"].tolist() == [1, *[0] * (QKI_TOKENS - 2), 1]


def test_every_saved_protein_matches_the_fasta(cfg, protein_tokenizer) -> None:
    import torch
    from coral.data import read_fasta

    from src.coral_pipeline.proteins import load_protein_states

    saved = torch.load(cfg.paths.coral_protein_states, weights_only=True)["embeddings"]
    in_fasta = set(read_fasta(cfg.paths.rbp_fasta)["seq id"])
    assert set(saved) <= in_fasta
    for rbp in saved:
        protein = load_protein_states(
            cfg.paths.coral_protein_states, cfg.paths.rbp_fasta, rbp, protein_tokenizer
        )
        assert len(protein["last_hidden_state"]) == len(protein["input_ids"])


@pytest.fixture
def small_files(tmp_path, protein_tokenizer):
    """A FASTA with two proteins and a states file that holds only the first."""
    import torch

    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(f">AAA|gene=AAA\n{SEQUENCE}\n>BBB|gene=BBB\n{SEQUENCE}\n")
    input_ids = protein_tokenizer(SEQUENCE, return_tensors="pt")["input_ids"][0]
    entry = {
        "last_hidden_state": torch.zeros(len(input_ids), HIDDEN),
        "input_ids": input_ids,
        "sequence_sha256": hashlib.sha256(SEQUENCE.encode()).hexdigest(),
    }
    cache = tmp_path / "states.pt"
    torch.save({"embeddings": {"AAA": entry}}, cache)
    return cache, fasta, entry


def test_small_files_load(small_files, protein_tokenizer) -> None:
    from src.coral_pipeline.proteins import load_protein_states

    cache, fasta, entry = small_files
    protein = load_protein_states(cache, fasta, "AAA", protein_tokenizer)
    assert tuple(protein["last_hidden_state"].shape) == (len(SEQUENCE) + 2, HIDDEN)
    assert protein["input_ids"].tolist() == entry["input_ids"].tolist()


@pytest.mark.parametrize(
    ("rbp", "message"),
    [("CCC", "absent from .*proteins.fasta"), ("BBB", "absent from the protein states")],
)
def test_missing_rbp_is_refused(small_files, protein_tokenizer, rbp, message) -> None:
    from src.coral_pipeline.proteins import load_protein_states

    cache, fasta, _ = small_files
    with pytest.raises(ValueError, match=message):
        load_protein_states(cache, fasta, rbp, protein_tokenizer)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("sequence", "computed from another sequence"),
        ("token_ids", "token IDs of AAA do not match"),
        ("dimensions", r"must have shape \[tokens, hidden\]"),
    ],
)
def test_states_of_another_sequence_are_refused(
    small_files, protein_tokenizer, change, message
) -> None:
    import torch

    from src.coral_pipeline.proteins import load_protein_states

    cache, fasta, entry = small_files
    if change == "sequence":  # one residue changed in the FASTA
        fasta.write_text(f">AAA|gene=AAA\n{SEQUENCE[:-1]}A\n")
    elif change == "token_ids":  # same sequence hash, other saved tokens
        torch.save({"embeddings": {"AAA": {**entry, "input_ids": entry["input_ids"][:-1]}}}, cache)
    else:
        state = entry["last_hidden_state"].unsqueeze(0)
        torch.save({"embeddings": {"AAA": {**entry, "last_hidden_state": state}}}, cache)
    with pytest.raises(ValueError, match=message):
        load_protein_states(cache, fasta, "AAA", protein_tokenizer)
