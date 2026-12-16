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


def test_saved_states_equal_the_existing_file(cfg, tmp_path) -> None:
    """``save_protein_states`` against the file the collaborator's cache script wrote (GPU run)."""
    import json

    import torch

    from src.coral_pipeline.proteins import save_protein_states
    from src.proteins.registry import read_fasta, write_fasta

    records = {
        header.partition("|")[0]: (header, seq) for header, seq in read_fasta(cfg.paths.rbp_fasta)
    }
    names = sorted(records, key=lambda name: len(records[name][1]))[:2] + ["QKI"]
    write_fasta(tmp_path / "three.fasta", [records[name] for name in names])
    run_cfg = load_config(
        "coral",
        [
            "model.device=cpu",
            "protein_states.batch_size=2",
            f"protein_states.fasta={tmp_path}/three.fasta",
            f"protein_states.output={tmp_path}/states.pt",
        ],
    )

    output = save_protein_states(run_cfg)

    ours = torch.load(output, weights_only=True)
    theirs = torch.load(cfg.paths.coral_protein_states, weights_only=True)
    assert list(ours) == list(theirs)
    assert list(ours["embeddings"]) == names
    for key in ("model", "input", "embedding_config"):
        assert list(ours[key]) == list(theirs[key])
    assert {**ours["model"], "adapter_checkpoint": ""} == {
        **theirs["model"],
        "adapter_checkpoint": "",
    }
    for name in names:
        mine, saved = ours["embeddings"][name], theirs["embeddings"][name]
        assert list(mine) == list(saved)
        assert torch.equal(mine["input_ids"], saved["input_ids"])
        assert torch.equal(mine["attention_mask"], saved["attention_mask"])
        assert mine["sequence_sha256"] == saved["sequence_sha256"]
        assert mine["source_fasta_header"] == saved["source_fasta_header"]
        gap = (mine["last_hidden_state"] - saved["last_hidden_state"]).abs().max().item()
        print(f"{name}: max |ours - saved| state {gap:.2e}")
        assert gap < 1e-4
    manifest = json.loads((tmp_path / "states.pt.json").read_text())
    assert manifest["protein_ids"] == sorted(names)

    with pytest.raises(FileExistsError):
        save_protein_states(run_cfg)
