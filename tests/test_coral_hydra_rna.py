"""Full-length HydraRNA CORAL variant: the state cache, the batch builder and the model.

Everything here runs on the CPU with random states: no HydraRNA, no weights, no fold files.
HydraRNA itself cannot be imported next to this package (its fairseq pins an old Hydra, and
its kernels are CUDA-only), which is why the encoder's output is cached; these tests cover the
cache format and the model that reads it. The tests that build the model need the CORAL
repository on the import path and are skipped without it.
"""

from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")

from omegaconf import OmegaConf

from src.config import load_config
from src.coral_pipeline import hydra_rna
from src.coral_pipeline.rna_fm import _sha256

RNA_HIDDEN = 20
PROTEIN_HIDDEN = 16
CORAL_HIDDEN = 48  # a multiple of CORAL's 12 attention heads
MODEL = {
    "checkpoint": "weights/HydraRNA_model.pt",
    "architecture": "HydraAttRNA12",
    "hidden_size": RNA_HIDDEN,
    "max_positions": 10242,
    # The cache always keeps HydraRNA's <s>/</s>, as the collaborator's RNA-FM path does; whether
    # training reads them is a separate setting that needs no new cache.
    "keep_special_tokens": True,
}


def fake_states(n_tokens: int, hidden: int, seed: int) -> torch.Tensor:
    """States that survive the float16 round trip of the cache exactly."""
    generator = torch.Generator().manual_seed(seed)
    return torch.randn(n_tokens, hidden, generator=generator).to(torch.float16).to(torch.float32)


def fake_rnas(lengths: list[int] | None = None) -> dict[str, str]:
    """RNAs of the given lengths; the default includes the longest RNA of CORAL's folds.

    The model tests pass short lengths instead: CORAL's RNA self-attention is quadratic in the
    RNA, so one 5,999-token row needs 12 x 5999^2 x 4 bytes = 1.7 GB per attention tensor on
    the CPU in float32, several of those per layer, and the test is killed. Length only has to
    be realistic where the cache is tested; the model's arithmetic does not depend on it.
    """
    generator = random.Random(0)
    return {
        f"R{index}": "".join(generator.choices("ACGT", k=length))
        for index, length in enumerate(lengths if lengths is not None else [15, 1001, 3, 5999])
    }


def short_rnas() -> dict[str, str]:
    """RNAs small enough to run CORAL's cross-attention stack on the CPU."""
    return fake_rnas([15, 37, 3, 60])


def tokens(sequence: str, model: dict | None = None) -> int:
    """States HydraRNA gives for one sequence, as the store expects them."""
    keep = {**MODEL, **(model or {})}["keep_special_tokens"]
    return len(sequence) + hydra_rna.SPECIAL_TOKENS * bool(keep)


def write_store(directory, rnas: dict[str, str], model: dict | None = None):
    """Write a store holding one state per token of every RNA."""
    with hydra_rna.RNAStateWriter(directory, {**MODEL, **(model or {})}) as writer:
        for index, (rna_id, sequence) in enumerate(rnas.items()):
            writer.add(rna_id, sequence, fake_states(tokens(sequence, model), RNA_HIDDEN, index))
    return directory


def fake_pairs(rnas: dict[str, str]) -> tuple[list[dict], dict]:
    """Pairs over the given RNAs, with protein states in the collaborator's format."""
    proteins = {"P1": "MKV", "P2": "MKVLAAGG"}
    states = {
        name: {
            "last_hidden_state": fake_states(len(sequence) + 2, PROTEIN_HIDDEN, index),
            "sequence_sha256": _sha256(sequence),
        }
        for index, (name, sequence) in enumerate(proteins.items())
    }
    pairs = [
        {
            "RNA_id": rna_id,
            "Protein_id": protein,
            "RNA_seqs": sequence,
            "Prot_seqs": proteins[protein],
            "labels": index % 2,
        }
        for index, ((rna_id, sequence), protein) in enumerate(
            zip(rnas.items(), ["P1", "P2", "P1", "P2"], strict=False)
        )
    ]
    return pairs, states


# ---- the state cache ------------------------------------------------------------------------


def test_states_come_back_unchanged(tmp_path) -> None:
    rnas = fake_rnas()
    store = hydra_rna.RNAStateStore(write_store(tmp_path / "states", rnas))

    assert store.manifest["rna_count"] == len(rnas)
    assert store.manifest["total_tokens"] == sum(tokens(s) for s in rnas.values())
    assert store.model["unprojected"] is True
    assert store.model["dtype"] == "float16"
    for index, (rna_id, sequence) in enumerate(rnas.items()):
        state = store.state(rna_id, sequence)
        assert state.dtype == torch.float32
        assert torch.equal(state, fake_states(tokens(sequence), RNA_HIDDEN, index))


def test_the_special_tokens_can_be_dropped_on_read_without_a_new_cache(tmp_path) -> None:
    rnas = fake_rnas()
    directory = write_store(tmp_path / "states", rnas)  # written with <s> and </s>
    with_specials = hydra_rna.RNAStateStore(directory, use_special_tokens=True)
    without = hydra_rna.RNAStateStore(directory, use_special_tokens=False)

    for rna_id, sequence in rnas.items():
        kept = with_specials.state(rna_id, sequence)
        dropped = without.state(rna_id, sequence)
        assert kept.shape[0] == len(sequence) + hydra_rna.SPECIAL_TOKENS
        assert dropped.shape[0] == len(sequence)  # the nucleotides only
        assert torch.equal(dropped, kept[1:-1])  # the same rows, both ends removed


def test_special_tokens_cannot_be_used_when_they_were_not_cached(tmp_path) -> None:
    rnas = fake_rnas()
    no_specials = {"keep_special_tokens": False}
    directory = write_store(tmp_path / "states", rnas, no_specials)

    store = hydra_rna.RNAStateStore(directory, use_special_tokens=False)
    assert store.state("R0", rnas["R0"]).shape[0] == len(rnas["R0"])
    with pytest.raises(ValueError, match="cannot be used"):
        hydra_rna.RNAStateStore(directory, use_special_tokens=True)


def test_an_interrupted_run_leaves_no_readable_store(tmp_path) -> None:
    writer = hydra_rna.RNAStateWriter(tmp_path / "states", MODEL)
    writer.add("R0", "ACGT", fake_states(tokens("ACGT"), RNA_HIDDEN, 0))
    with pytest.raises(FileNotFoundError):  # no manifest: the store cannot be read by mistake
        hydra_rna.RNAStateStore(tmp_path / "states")
    writer.close()
    assert hydra_rna.RNAStateStore(tmp_path / "states").manifest["rna_count"] == 1


def test_a_truncated_state_file_is_refused(tmp_path) -> None:
    directory = write_store(tmp_path / "states", fake_rnas())
    path = directory / hydra_rna.EMBEDDINGS_NAME
    path.write_bytes(path.read_bytes()[:-2])
    with pytest.raises(ValueError, match="bytes, the manifest describes"):
        hydra_rna.RNAStateStore(directory)


def test_another_schema_version_is_refused(tmp_path) -> None:
    directory = write_store(tmp_path / "states", fake_rnas())
    path = directory / hydra_rna.MANIFEST_NAME
    manifest = json.loads(path.read_text())
    manifest["schema_version"] = hydra_rna.SCHEMA_VERSION + 1
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="this reader expects"):
        hydra_rna.RNAStateStore(directory)


@pytest.mark.parametrize(
    ("rna_id", "sequence", "message"),
    [("R9", "ACGT", "no states for RNA_id"), ("R0", "ACGT", "of another sequence")],
)
def test_unknown_or_changed_rnas_are_refused(tmp_path, rna_id, sequence, message) -> None:
    store = hydra_rna.RNAStateStore(write_store(tmp_path / "states", fake_rnas()))
    with pytest.raises(ValueError, match=message):
        store.state(rna_id, sequence)


def test_the_writer_refuses_bad_states(tmp_path) -> None:
    good = tokens("ACGT")
    with hydra_rna.RNAStateWriter(tmp_path / "states", MODEL) as writer:
        writer.add("R0", "ACGT", fake_states(good, RNA_HIDDEN, 0))
        with pytest.raises(ValueError, match="already written"):
            writer.add("R0", "ACGT", fake_states(good, RNA_HIDDEN, 0))
        with pytest.raises(ValueError, match="must have shape"):
            writer.add("R1", "ACGT", fake_states(good, RNA_HIDDEN + 1, 0))
        with pytest.raises(ValueError, match="must have shape"):
            writer.add("R1", "ACGT", fake_states(good, RNA_HIDDEN, 0).unsqueeze(0))
        with pytest.raises(ValueError, match="empty sequence"):
            writer.add("R1", "", fake_states(good, RNA_HIDDEN, 0))
        # one state per nucleotide plus the two special tokens, or the encoding was truncated
        for wrong in (0, good - 1, good + 1, len("ACGT")):
            with pytest.raises(ValueError, match="truncated or misaligned"):
                writer.add("R1", "ACGT", fake_states(wrong, RNA_HIDDEN, 0))
    with pytest.raises(ValueError, match="needs 'hidden_size'"):
        hydra_rna.RNAStateWriter(tmp_path / "other", {"keep_special_tokens": False})


def test_states_of_another_model_or_fold_are_refused(tmp_path) -> None:
    rnas = fake_rnas()
    directory = write_store(tmp_path / "states", rnas)
    pairs, _ = fake_pairs(rnas)
    check = MODEL["checkpoint"]

    store = hydra_rna.load_fold_rna_states(directory, pairs, check, RNA_HIDDEN, True)
    assert store.entries.keys() == rnas.keys()
    # the special-token setting is the reader's, so both values load the same cache
    assert hydra_rna.load_fold_rna_states(directory, pairs, check, RNA_HIDDEN, False)
    with pytest.raises(ValueError, match="was made with"):
        hydra_rna.load_fold_rna_states(directory, pairs, "another-checkpoint", RNA_HIDDEN, True)
    with pytest.raises(ValueError, match="was made with"):
        hydra_rna.load_fold_rna_states(directory, pairs, check, RNA_HIDDEN + 1, True)
    with pytest.raises(ValueError, match="lacks 1 RNAs"):
        hydra_rna.load_fold_rna_states(
            directory, [{**pairs[0], "RNA_id": "R9"}], check, RNA_HIDDEN, True
        )
    with pytest.raises(ValueError, match="states of 1 RNAs are of another sequence"):
        hydra_rna.load_fold_rna_states(
            directory, [{**pairs[0], "RNA_seqs": "ACGT"}], check, RNA_HIDDEN, True
        )


def test_a_truncated_encoding_is_caught_for_the_whole_fold(tmp_path) -> None:
    """The guarantee that no RNA was silently truncated, checked RNA by RNA on load."""
    rnas = fake_rnas()
    directory = write_store(tmp_path / "states", rnas)
    pairs, _ = fake_pairs(rnas)
    path = directory / hydra_rna.MANIFEST_NAME
    manifest = json.loads(path.read_text())
    manifest["rnas"]["R3"]["n_tokens"] -= 1  # as if the longest RNA had lost a nucleotide
    path.write_text(json.dumps(manifest))

    with pytest.raises(ValueError, match="truncated or misaligned"):
        hydra_rna.load_fold_rna_states(directory, pairs, MODEL["checkpoint"], RNA_HIDDEN, True)


# ---- the batch builder ----------------------------------------------------------------------


def test_one_batch_row_per_pair_at_full_length(tmp_path) -> None:
    rnas = fake_rnas()
    pairs, protein_states = fake_pairs(rnas)
    store = hydra_rna.RNAStateStore(write_store(tmp_path / "states", rnas))
    batch = hydra_rna.PairCollator(store, protein_states)(pairs)

    lengths = [tokens(pair["RNA_seqs"]) for pair in pairs]  # whole RNA, never a window
    assert batch["rna_batch"]["hidden_states"].shape == (len(pairs), max(lengths), RNA_HIDDEN)
    assert batch["rna_batch"]["attention_mask"].sum(dim=1).tolist() == lengths  # no tiling
    assert batch["pair_labels"].tolist() == [pair["labels"] for pair in pairs]
    assert batch["pair_ids"] == [f"{p['RNA_id']}|{p['Protein_id']}" for p in pairs]
    protein_lengths = [len(pair["Prot_seqs"]) + 2 for pair in pairs]
    assert batch["protein_mask"].sum(dim=1).tolist() == protein_lengths
    assert batch["protein_hidden_states"].shape == (
        len(pairs),
        max(protein_lengths),
        PROTEIN_HIDDEN,
    )
    for index, pair in enumerate(pairs):  # every row holds the states of its own pair
        length = tokens(pair["RNA_seqs"])
        row = batch["rna_batch"]["hidden_states"][index]
        assert torch.equal(row[:length], store.state(pair["RNA_id"], pair["RNA_seqs"]))
        assert not row[length:].any()  # padding is zero


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"Protein_id": "P9"}, "no valid token states"),
        ({"Prot_seqs": "MKA"}, "does not match"),
        ({"labels": 2}, "non-binary"),
        ({"RNA_id": "R9"}, "no states for RNA_id"),
        ({"RNA_seqs": "ACGT"}, "of another sequence"),
    ],
)
def test_bad_pairs_are_refused(tmp_path, change: dict, message: str) -> None:
    rnas = fake_rnas()
    pairs, protein_states = fake_pairs(rnas)
    store = hydra_rna.RNAStateStore(write_store(tmp_path / "states", rnas))
    collator = hydra_rna.PairCollator(store, protein_states)
    with pytest.raises(ValueError, match=message):
        collator([{**pairs[0], **change}])
    with pytest.raises(ValueError, match="at least one"):
        collator([])


# ---- the model (needs the CORAL repository) -------------------------------------------------


@pytest.fixture(scope="module")
def coral_repo() -> None:
    """Put the CORAL clone on the import path, or skip."""
    from src.config import load_config
    from src.coral_pipeline.loading import add_coral_repo

    repo = load_config("coral_rna_fm").model.repo
    try:
        add_coral_repo(repo)
        import coral.model  # noqa: F401
    except Exception as error:  # noqa: BLE001 - any failure means the repo is unusable here
        pytest.skip(f"the CORAL repository is not importable ({repo}): {error}")


def build(seed: int = 0):
    torch.manual_seed(seed)
    model = hydra_rna.build_hydra_rna_coral(RNA_HIDDEN, PROTEIN_HIDDEN, CORAL_HIDDEN, 2)
    return model.eval()  # CORAL's hidden dropout is 0.1; eval makes a forward reproducible


def test_the_model_scores_a_batch_and_trains_every_added_part(tmp_path, coral_repo) -> None:
    rnas = short_rnas()
    pairs, protein_states = fake_pairs(rnas)
    store = hydra_rna.RNAStateStore(write_store(tmp_path / "states", rnas))
    batch = hydra_rna.PairCollator(store, protein_states)(pairs)
    model = build()

    logits = model(batch["rna_batch"], batch["protein_mask"], batch["protein_hidden_states"])
    assert logits.shape == (len(pairs), 2)  # one prediction per pair, no pooling
    assert torch.isfinite(logits).all()

    logits.sum().backward()
    trained = {name for name, p in model.named_parameters() if p.requires_grad}
    assert {"rna_encoder.projection.weight", "protein_projection.weight"} <= trained
    assert any(name.startswith("cross_encoder") for name in trained)
    assert any(name.startswith("pooler") for name in trained)
    assert {"classifier.weight", "classifier.bias"} <= trained
    without_gradient = [
        name for name, p in model.named_parameters() if p.requires_grad and p.grad is None
    ]
    assert not without_gradient


def test_padding_does_not_change_a_pair(tmp_path, coral_repo) -> None:
    """A pair must score the same alone as in a batch with a longer RNA beside it."""
    rnas = short_rnas()
    pairs, protein_states = fake_pairs(rnas)
    store = hydra_rna.RNAStateStore(write_store(tmp_path / "states", rnas))
    collator = hydra_rna.PairCollator(store, protein_states)
    model = build()

    batch = collator(pairs)
    together = model(batch["rna_batch"], batch["protein_mask"], batch["protein_hidden_states"])
    for index, pair in enumerate(pairs):
        one = collator([pair])
        alone = model(one["rna_batch"], one["protein_mask"], one["protein_hidden_states"])
        torch.testing.assert_close(alone[0], together[index], rtol=1e-4, atol=1e-5)


def test_the_encoder_refuses_states_that_do_not_fit(coral_repo) -> None:
    encoder = hydra_rna.CachedRNAEncoder(RNA_HIDDEN, CORAL_HIDDEN)
    states = torch.randn(2, 5, RNA_HIDDEN)
    mask = torch.ones(2, 5, dtype=torch.long)

    assert encoder(states, mask).shape == (2, 5, CORAL_HIDDEN)
    with pytest.raises(ValueError, match=r"\[batch, tokens, hidden\]"):
        encoder(states[0], mask[0])
    with pytest.raises(ValueError, match="match the RNA attention mask"):
        encoder(states, mask[:, :4])
    with pytest.raises(ValueError, match="hidden size"):
        encoder(torch.randn(2, 5, RNA_HIDDEN + 1), mask)


# --- the collaborator's protocol -------------------------------------------------------------------------
# The variant is only a fair comparison if it trains the way the collaborator's RNA-FM run did, so the
# settings we share with him are checked against the arguments his own run saved. The windowing
# keys (window_length, window_stride) are deliberately absent here: full-length is the change.

MISAAC_ARGUMENTS = Path("results/coral_rna_fm/componentwise_splits_60_80/fold_256/arguments.txt")
SHARED_SETTINGS = {
    "epochs": ("train", "epochs", int),
    "lr": ("train", "lr", float),
    "num_workers": ("train", "num_workers", int),
    "parent_batch_size": ("train", "parent_batch_size", int),
    "seed": ("train", "seed", int),
    "warmup_pct": ("train", "warmup_pct", float),
    "protein_encoder": ("model", "protein_encoder", str),
    "split": ("fold", "split", str),
    "fold": ("fold", "number", int),
}


def test_the_protocol_matches_the_collaborators_rna_fm_run() -> None:
    """Every setting shared with the collaborator's run has his value in our config."""
    if not MISAAC_ARGUMENTS.exists():
        pytest.skip(f"{MISAAC_ARGUMENTS} is not here")
    saved = dict(
        line.split("=", 1) for line in MISAAC_ARGUMENTS.read_text().splitlines() if "=" in line
    )
    cfg = load_config("coral_hydra_rna")
    differences = {
        key: (saved[key], cfg[section][field])
        for key, (section, field, cast) in SHARED_SETTINGS.items()
        if cast(saved[key]) != cast(cfg[section][field])
    }
    assert not differences, f"settings that differ from the collaborator's run: {differences}"


def test_the_windowing_settings_are_gone() -> None:
    """Nothing in our config pools windows: a pair is one full-length forward pass."""
    cfg = load_config("coral_hydra_rna")
    text = OmegaConf.to_yaml(cfg)
    assert "window" not in text
    assert "chunk" not in text


# --- the training run itself -------------------------------------------------------------------
# A whole run on a synthetic fold, on the CPU: the epoch loop, metrics.csv, the per-epoch
# checkpoints, resume.pt and the guard that refuses to overwrite a finished run. This is the code
# the long GPU job executes, so it is worth running before that job starts.


def tiny_fold(tmp_path: Path, lengths: tuple[int, ...] = (9, 12, 7, 15)):
    """A two-split fold with its RNA cache, protein states and a config, all under ``tmp_path``."""
    generator = random.Random(3)
    proteins = {"P1": "MKVLA", "P2": "MKV"}
    rows = [
        {
            "RNA_id": f"R{index}",
            "Protein_id": name,
            "RNA_seqs": "".join(generator.choices("ACGT", k=length)),
            "Prot_seqs": proteins[name],
            "labels": index % 2,
        }
        for index, (length, name) in enumerate(zip(lengths, ("P1", "P2", "P1", "P2"), strict=True))
    ]
    fold_dir = tmp_path / "fold"
    fold_dir.mkdir()
    import pandas as pd

    pd.DataFrame(rows[:2]).to_csv(fold_dir / "train.csv", index=False)
    pd.DataFrame(rows[2:]).to_csv(fold_dir / "val.csv", index=False)

    states = tmp_path / "rna_states"
    with hydra_rna.RNAStateWriter(states, dict(MODEL)) as writer:
        for seed, row in enumerate(rows):
            writer.add(
                row["RNA_id"],
                row["RNA_seqs"],
                fake_states(tokens(row["RNA_seqs"]), RNA_HIDDEN, seed),
            )
    protein_path = tmp_path / "proteins.pt"
    torch.save(
        {
            "model": {
                "protein_encoder": "esm",
                "hidden_size": PROTEIN_HIDDEN,
                "unprojected": True,
            },
            "embeddings": {
                name: {
                    "last_hidden_state": torch.randn(len(sequence) + 2, PROTEIN_HIDDEN),
                    "sequence_sha256": _sha256(sequence),
                }
                for name, sequence in proteins.items()
            },
        },
        protein_path,
    )
    return OmegaConf.create(
        {
            "paths": {
                "coral_hydra_rna_checkpoint_dir": str(tmp_path / "checkpoints"),
                "coral_hydra_rna_results_dir": str(tmp_path / "results"),
            },
            "fold": {
                "split": "synthetic",
                "number": 1,
                "dir": str(fold_dir),
                "protein_states": str(protein_path),
            },
            "model": {
                "coral_repo": load_config("coral_hydra_rna").model.coral_repo,
                "protein_encoder": "esm",
                "checkpoint": MODEL["checkpoint"],
                "rna_hidden_size": RNA_HIDDEN,
                "protein_hidden_size": PROTEIN_HIDDEN,
                "hidden_size": CORAL_HIDDEN,
                "num_cross_layers": 1,
                "device": "cpu",
            },
            "rna": {"states": str(states), "use_special_tokens": True},
            "train": {
                "epochs": 2,
                "parent_batch_size": 1,
                "lr": 1.0e-4,
                "warmup_pct": 0.05,
                "num_workers": 0,
                "seed": 42,
                "overwrite": False,
            },
            "evaluate": {"checkpoint": None},
        }
    )


def test_a_whole_training_run(coral_repo: None, tmp_path: Path) -> None:
    """Two epochs write the metrics and one checkpoint per epoch, and can be evaluated."""
    import csv as csv_module

    from src.coral_pipeline.train_hydra_rna import (
        RESUME_NAME,
        evaluate_hydra_rna,
        train_hydra_rna,
    )

    cfg = tiny_fold(tmp_path)
    result_dir = train_hydra_rna(cfg)
    rows = list(csv_module.DictReader((result_dir / "metrics.csv").open()))
    assert [(row["epoch"], row["phase"]) for row in rows] == [
        ("1", "train"),
        ("1", "validation"),
        ("2", "train"),
        ("2", "validation"),
    ]
    for row in rows:  # every metric is a real number, not a NaN from an empty split
        for column in ("loss", "accuracy", "f1", "mcc"):
            assert row[column] not in ("", "nan")
    assert (result_dir / "arguments.txt").exists()
    checkpoints = Path(cfg.paths.coral_hydra_rna_checkpoint_dir) / "synthetic" / "fold_1"
    assert sorted(p.name for p in checkpoints.glob("*.pt")) == [
        "epoch-1.pt",
        "epoch-2.pt",
        RESUME_NAME,
    ]
    saved = torch.load(checkpoints / "epoch-2.pt", map_location="cpu", weights_only=False)
    assert set(saved) == {"trainable_state_dict", "arguments"}  # the collaborator's format
    assert evaluate_hydra_rna(cfg).keys() == {"loss", "accuracy", "f1", "mcc"}


def test_a_finished_run_is_resumed_and_never_overwritten(coral_repo: None, tmp_path: Path) -> None:
    """Running again continues from resume.pt and keeps the finished epochs; without it, it refuses."""
    import csv as csv_module

    from src.coral_pipeline.train_hydra_rna import RESUME_NAME, train_hydra_rna

    cfg = tiny_fold(tmp_path)
    result_dir = train_hydra_rna(cfg)
    first = (result_dir / "metrics.csv").read_text()

    # Same settings again: resume.pt says all epochs are done, so nothing is recomputed.
    assert train_hydra_rna(cfg) == result_dir
    assert (result_dir / "metrics.csv").read_text() == first

    # Two more epochs continue from epoch 2 instead of starting over.
    cfg.train.epochs = 4
    train_hydra_rna(cfg)
    rows = list(csv_module.DictReader((result_dir / "metrics.csv").open()))
    assert [row["epoch"] for row in rows] == ["1", "1", "2", "2", "3", "3", "4", "4"]
    assert rows[0] == next(iter(csv_module.DictReader((result_dir / "metrics.csv").open())))

    # Without resume.pt the finished results are not replaced.
    (Path(cfg.paths.coral_hydra_rna_checkpoint_dir) / "synthetic" / "fold_1" / RESUME_NAME).unlink()
    with pytest.raises(ValueError, match="train.overwrite=true"):
        train_hydra_rna(cfg)
    cfg.train.overwrite = True
    train_hydra_rna(cfg)  # explicitly allowed
