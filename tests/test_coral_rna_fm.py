"""RNA-FM CORAL variant against the collaborator's original modules.

The originals are not part of this repository (a colleague's code, not ours to publish). Where
they are not on the machine, this whole module is skipped; the port they verify is described in
``docs/CORAL.md``.

Most tests run the original and ours on the same inputs and compare the results. The first
tests need only PyTorch (skipped where it is not installed). The tests of the model's head
(ours, not in the original) use a small random model and need the CORAL clone (skipped
without it). Those marked ``coral_rna_fm`` need the ``coral-rna-fm`` environment, RNA-FM, the
fold's protein states and the collaborator's epoch-4 checkpoint: ``pytest -m coral_rna_fm``.
"""

from __future__ import annotations

import importlib
import os
import random
import sys
import types
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")

from src.config import load_config

CFG = load_config("coral_rna_fm", ["model.device=cpu"])
os.environ.setdefault("HF_HOME", CFG.paths.hf_cache_dir)  # read when transformers is imported

from src.coral_pipeline import rna_fm

ORIGINALS = Path(__file__).resolve().parents[1] / "scripts/originals/coral/rna_fm_overlay/src/coral"
# The originals are a colleague's code: kept on this machine, never in the repository, so these
# parity tests are skipped wherever they are absent (see docs/REPRODUCIBILITY.md).
if not ORIGINALS.is_dir():
    pytest.skip(
        "the collaborator's original modules are not on this machine", allow_module_level=True
    )

# the collaborator's files import each other relatively: give them a package of their own.
sys.modules["original_coral"] = types.ModuleType("original_coral")
sys.modules["original_coral"].__path__ = [str(ORIGINALS)]
long_rna = importlib.import_module("original_coral.long_rna")
rna_fm_data = importlib.import_module("original_coral.rna_fm_data")


@pytest.mark.parametrize(
    ("window_length", "stride"), [(1001, 500), (1001, 1001), (10, 3), (7, 1), (1, 1)]
)
def test_tiling_equals_the_original(window_length: int, stride: int) -> None:
    generator = random.Random(0)
    lengths = [1, window_length - 1, window_length, window_length + 1, 2300, 5003]
    lengths += [generator.randint(1, 6000) for _ in range(40)]
    for length in filter(None, lengths):
        sequence = "".join(generator.choices("ACGT", k=length))
        ours = rna_fm.tile_rna_sequence(sequence, window_length, stride)
        theirs = long_rna.tile_rna_sequence(sequence, window_length=window_length, stride=stride)
        assert [(c.start, c.end, c.sequence) for c in ours] == [
            (c.start, c.end, c.sequence) for c in theirs
        ]
        covered = set().union(*(range(c.start, c.end) for c in ours))
        assert covered == set(range(length))
        assert all(c.sequence == sequence[c.start : c.end] for c in ours)


def test_pooling_equals_the_original() -> None:
    generator = torch.Generator().manual_seed(0)
    for pair_count in (1, 2, 7, 50):
        # every pair gets one window, then 200 more windows at random
        pairs = torch.cat(
            [torch.arange(pair_count), torch.randint(pair_count, (200,), generator=generator)]
        )
        for dtype in (torch.float32, torch.bfloat16):  # training runs under bfloat16 autocast
            logits = (10 * torch.randn(len(pairs), generator=generator)).to(dtype)
            ours = rna_fm.normalized_logsumexp_pool(logits, pairs, pair_count)
            theirs = long_rna.normalized_logsumexp_pool(logits, pairs, pair_count=pair_count)
            assert ours.dtype == theirs.dtype
            assert torch.equal(ours, theirs)


def test_pooling_value_and_gradient() -> None:
    logits = torch.tensor([0.0, 0.0, 2.0], requires_grad=True)
    pooled = rna_fm.normalized_logsumexp_pool(logits, torch.tensor([0, 0, 1]), 2)
    torch.testing.assert_close(pooled, torch.tensor([0.0, 2.0]))  # equal windows: their value
    pooled.sum().backward()
    torch.testing.assert_close(logits.grad, torch.tensor([0.5, 0.5, 1.0]))


def tile(module, sequence: str, window_length: int, stride: int):
    return module.tile_rna_sequence(sequence, window_length=window_length, stride=stride)


def pool(module, logits: list[float], pairs, pair_count: int):
    return module.normalized_logsumexp_pool(
        torch.tensor(logits), torch.tensor(pairs), pair_count=pair_count
    )


@pytest.mark.parametrize(
    ("function", "arguments", "message"),
    [
        (tile, ("", 5, 5), "nonempty"),
        (tile, ("A", 0, 1), "positive"),
        (tile, ("A", 5, 6), "stride"),
        (pool, ([1.0], [1], 2), "no chunks"),
        (pool, ([1.0], [2], 2), r"\[0, pair_count"),
        (pool, ([1.0, 1.0], [0], 1), "matching"),
        (pool, ([1.0], [0.0], 1), "torch.long"),
    ],
)
def test_bad_input_is_refused_like_the_original(function, arguments, message: str) -> None:
    for module in (rna_fm, long_rna):
        with pytest.raises(ValueError, match=message):
            function(module, *arguments)


class FakeEncoder:
    """Stands in for RNA-FM in the batch builder: one token per nucleotide."""

    def tokenize(self, sequences):
        ids = [torch.tensor([ord(letter) for letter in sequence]) for sequence in sequences]
        mask = [torch.ones(len(row), dtype=torch.long) for row in ids]
        pad = torch.nn.utils.rnn.pad_sequence
        return {"input_ids": pad(ids, batch_first=True), "attention_mask": pad(mask, True)}


def fake_pairs() -> tuple[list[dict], dict]:
    generator = random.Random(1)
    proteins = {"P1": "MKV", "P2": "MKVLAAGG", "P3": "M"}
    states = {
        name: {
            "last_hidden_state": torch.randn(len(sequence) + 2, 5),
            "sequence_sha256": rna_fm._sha256(sequence),
        }
        for name, sequence in proteins.items()
    }
    del states["P3"]["sequence_sha256"]  # the original accepts entries without a hash
    pairs = [
        {
            "RNA_id": f"R{index}",
            "Protein_id": protein,
            "RNA_seqs": "".join(generator.choices("ACGT", k=length)),
            "Prot_seqs": proteins[protein],
            "labels": index % 2,
        }
        for index, (protein, length) in enumerate([("P1", 4), ("P2", 37), ("P3", 10), ("P1", 23)])
    ]
    return pairs, states


def test_batches_equal_the_original() -> None:
    pairs, states = fake_pairs()
    ours = rna_fm.ChunkCollator(FakeEncoder(), states, 10, 4)(pairs)
    theirs = rna_fm_data.RNAFMChunkCollator(
        FakeEncoder(), protein_state_cache={"embeddings": states}, window_length=10, stride=4
    )(pairs)
    assert ours["pair_ids"] == theirs["pair_ids"]
    assert len(ours["chunk_starts"]) == 1 + 8 + 1 + 5  # windows of the four RNAs
    for name, value in ours.items():
        if name == "rna_batch":
            assert all(torch.equal(value[key], theirs[name][key]) for key in value)
        elif name == "protein_mask":
            assert torch.equal(value, theirs["protein_batch"]["attention_mask"])
        elif name != "pair_ids":
            assert torch.equal(value, theirs[name])


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"Protein_id": "P9"}, "no valid token states"),
        ({"Prot_seqs": "MKA"}, "does not match"),
        ({"labels": 2}, "non-binary"),
    ],
)
def test_bad_pairs_are_refused_like_the_original(change: dict, message: str) -> None:
    pairs, states = fake_pairs()
    pair = [{**pairs[0], **change}]
    for collator in (
        rna_fm.ChunkCollator(FakeEncoder(), states, 10, 4),
        rna_fm_data.RNAFMChunkCollator(FakeEncoder(), protein_state_cache=states),
    ):
        with pytest.raises(ValueError, match=message):
            collator(pair)


def test_protein_states_of_another_model_or_sequence_are_refused(tmp_path) -> None:
    from src.coral_pipeline.train_rna_fm import load_fold_protein_states

    pairs, states = fake_pairs()
    states["P3"]["sequence_sha256"] = rna_fm._sha256("M")
    model = {"protein_encoder": "esm", "hidden_size": 5, "unprojected": True}
    path = tmp_path / "states.pt"

    torch.save({"model": model, "embeddings": states}, path)
    assert load_fold_protein_states(path, pairs, "esm", 5).keys() == states.keys()
    with pytest.raises(ValueError, match="was made with"):
        load_fold_protein_states(path, pairs, "another-encoder", 5)
    with pytest.raises(ValueError, match="another sequence"):
        load_fold_protein_states(path, [{**pairs[0], "Prot_seqs": "MKA"}], "esm", 5)
    with pytest.raises(ValueError, match="lacks 1 proteins"):
        load_fold_protein_states(path, [{**pairs[0], "Protein_id": "P9"}], "esm", 5)


# ---- the model's head, on a small random model (needs the CORAL clone) -----------------------

PROTEIN_HIDDEN = 16
CORAL_HIDDEN = 48  # a multiple of CORAL's 12 attention heads


class TinyRNAEncoder(torch.nn.Module):
    """Stands in for RNA-FM in the model: one learned state per token id, no context."""

    def __init__(self) -> None:
        super().__init__()
        self.embedding = torch.nn.Embedding(10, CORAL_HIDDEN)

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        return self.embedding(input_ids)


@pytest.fixture(scope="module")
def tiny_model() -> rna_fm.RNAFMCoral:
    from src.coral_pipeline.loading import add_coral_repo

    try:
        add_coral_repo(CFG.model.repo)
        import coral.model  # noqa: F401
    except Exception as error:  # noqa: BLE001 - any failure means the clone is unusable here
        pytest.skip(f"the CORAL clone is not importable ({CFG.model.repo}): {error}")
    torch.manual_seed(0)
    model = rna_fm.build_rna_fm_coral(TinyRNAEncoder(), PROTEIN_HIDDEN, CORAL_HIDDEN, 2)
    return model.eval()  # CORAL's hidden dropout is 0.1


def tiny_batch() -> tuple[dict, torch.Tensor, torch.Tensor]:
    """RNAs of 7 and 4 tokens against proteins of 6 and 4 tokens, padded on the right."""
    generator = torch.Generator().manual_seed(1)
    input_ids = torch.randint(1, 10, (2, 7), generator=generator)
    mask = torch.ones(2, 7, dtype=torch.long)
    input_ids[1, 4:], mask[1, 4:] = 0, 0
    protein = torch.randn(1, 6, PROTEIN_HIDDEN, generator=generator).repeat(2, 1, 1)
    protein_mask = torch.ones(2, 6, dtype=torch.long)
    protein[1, 4:], protein_mask[1, 4:] = 0, 0  # as pad_sequence pads the saved states
    rna_batch = {"input_ids": input_ids, "attention_mask": mask}
    return rna_batch, protein_mask, protein


def test_forward_equals_the_original_on_a_small_model(tiny_model: rna_fm.RNAFMCoral) -> None:
    sys.modules["original_coral.model"] = importlib.import_module("coral.model")
    original = importlib.import_module("original_coral.rna_fm_model").build_rna_fm_coral(
        TinyRNAEncoder(),
        protein_encoder_checkpoint="",
        protein_hidden_size=PROTEIN_HIDDEN,
        coral_hidden_size=CORAL_HIDDEN,
        num_cross_layers=2,
        load_protein_encoder=False,
    )
    original.load_state_dict(tiny_model.state_dict())
    rna_batch, protein_mask, protein = tiny_batch()
    with torch.inference_mode():
        theirs = original.eval()(
            rna_batch, {"attention_mask": protein_mask}, protein_hidden_states=protein
        )
        assert torch.equal(tiny_model(rna_batch, protein_mask, protein), theirs)


def test_head_scores_like_forward_and_returns_the_attentions(
    tiny_model: rna_fm.RNAFMCoral,
) -> None:
    rna_batch, protein_mask, protein = tiny_batch()
    with torch.inference_mode():
        logits = tiny_model(rna_batch, protein_mask, protein)
        states = tiny_model.rna_encoder(**rna_batch)
        head = tiny_model.head(states, rna_batch["attention_mask"], protein_mask, protein)
        assert torch.equal(head, logits)

        found, (rna_to_protein, protein_to_rna) = tiny_model.head(
            states, rna_batch["attention_mask"], protein_mask, protein, output_attentions=True
        )
        assert torch.equal(found, logits)
        assert rna_to_protein.shape == (2, 2, 12, 7, 6)  # [batch, layers, heads, RNA, protein]
        assert protein_to_rna.shape == (2, 2, 12, 6, 7)
        assert not protein_to_rna[1, ..., 4:].any()  # the RNA padding gets no attention
        assert not rna_to_protein[1, ..., 4:].any()  # nor does the protein padding
        alone = tiny_model(
            {key: value[1:, :4] for key, value in rna_batch.items()},
            protein_mask[1:, :4],
            protein[1:, :4],
        )
        torch.testing.assert_close(alone[0], logits[1])  # padding does not change a score

        # Cut states with their own mask score like an RNA batch of only those tokens (this
        # encoder has no context, so its states do not depend on the tokens around them).
        cut = {
            "input_ids": rna_batch["input_ids"][:, 1:4],
            "attention_mask": torch.ones(2, 3, dtype=torch.long),
        }
        torch.testing.assert_close(
            tiny_model.head(states[:, 1:4], cut["attention_mask"], protein_mask, protein),
            tiny_model(cut, protein_mask, protein),
        )


def test_protein_states_that_do_not_fit_are_refused(tiny_model: rna_fm.RNAFMCoral) -> None:
    rna_batch, protein_mask, protein = tiny_batch()
    states = tiny_model.rna_encoder(**rna_batch)
    for bad_mask, bad_states, message in (
        (protein_mask, protein[0], r"\[batch, tokens, hidden\]"),
        (protein_mask[:, :5], protein, "match the protein attention mask"),
        (protein_mask, protein[..., :-1], "incompatible hidden size"),
    ):
        with pytest.raises(ValueError, match=message):
            tiny_model(rna_batch, bad_mask, bad_states)
        with pytest.raises(ValueError, match=message):
            tiny_model.head(states, rna_batch["attention_mask"], bad_mask, bad_states)


# ---- real RNA-FM, the fold's protein states and the collaborator's checkpoint --------------------------

N_PAIRS = 6


@pytest.fixture(scope="module")
def cfg():
    from src.coral_pipeline.loading import add_coral_repo

    add_coral_repo(CFG.model.repo)
    sys.modules["original_coral.model"] = importlib.import_module("coral.model")
    # The first RNA-FM load of a process draws other random numbers than later ones (in the
    # library, for the original too): load once, so that both models are built alike.
    rna_fm.load_rna_fm(CFG.model.rna_fm, CFG.model.hidden_size, CFG.model.rna_fm_revision)
    return CFG


@pytest.fixture(scope="module")
def pairs(cfg) -> list[dict]:
    """Validation pairs: the three shortest RNAs of the first 400, and three of 1.5-2.5 kb
    (2 to 4 windows each)."""
    import pandas as pd

    rows = pd.read_csv(Path(cfg.fold.dir) / "val.csv", nrows=400)
    length = rows["RNA_seqs"].str.len()
    short = rows.loc[length.sort_values(kind="stable").index[: N_PAIRS // 2]]
    medium = rows[length.between(1500, 2500)].head(N_PAIRS // 2)
    return pd.concat([short, medium]).to_dict("records")


@pytest.fixture(scope="module")
def states(cfg, pairs) -> dict:
    from src.coral_pipeline.train_rna_fm import load_fold_protein_states

    return load_fold_protein_states(
        cfg.fold.protein_states, pairs, cfg.model.protein_encoder, cfg.model.protein_hidden_size
    )


def build_ours(cfg):
    torch.manual_seed(cfg.train.seed)
    encoder = rna_fm.load_rna_fm(cfg.model.rna_fm, cfg.model.hidden_size, cfg.model.rna_fm_revision)
    return rna_fm.build_rna_fm_coral(
        encoder, cfg.model.protein_hidden_size, cfg.model.hidden_size, cfg.model.num_cross_layers
    )


def build_theirs(cfg):
    torch.manual_seed(cfg.train.seed)
    source = importlib.import_module("original_coral.rna_fm_hf").load_huggingface_rna_fm()
    encoder = importlib.import_module("original_coral.rna_fm").FrozenRNAFMEncoder(source)
    return importlib.import_module("original_coral.rna_fm_model").build_rna_fm_coral(
        encoder, protein_encoder_checkpoint=cfg.model.protein_encoder, load_protein_encoder=False
    )


def trainable(model) -> dict:
    return {name: p for name, p in model.named_parameters() if p.requires_grad}


def margins_ours(model, batch):
    logits = model(batch["rna_batch"], batch["protein_mask"], batch["protein_hidden_states"])
    return rna_fm.normalized_logsumexp_pool(
        logits[:, 1] - logits[:, 0], batch["chunk_to_pair"], len(batch["pair_labels"])
    )


def margins_theirs(model, batch):
    logits = model(
        batch["rna_batch"],
        batch["protein_batch"],
        protein_hidden_states=batch["protein_hidden_states"],
    )
    return long_rna.normalized_logsumexp_pool(
        logits[:, 1] - logits[:, 0], batch["chunk_to_pair"], pair_count=len(batch["pair_labels"])
    )


@pytest.mark.coral_rna_fm
def test_model_equals_the_original(cfg, pairs, states) -> None:
    """Same initial weights, same scores with the collaborator's checkpoint, same training steps."""
    from src.coral_pipeline.train_rna_fm import load_trainable_state

    ours, theirs = build_ours(cfg), build_theirs(cfg)
    assert ours.rna_encoder.max_rna_length == theirs.rna_encoder.max_rna_length == 1024
    assert trainable(ours).keys() == trainable(theirs).keys()
    assert all(torch.equal(p, trainable(theirs)[name]) for name, p in trainable(ours).items())

    chunks = (cfg.chunks.window_length, cfg.chunks.stride)
    batch_ours = rna_fm.ChunkCollator(ours.rna_encoder, states, *chunks)(pairs)
    batch_theirs = rna_fm_data.RNAFMChunkCollator(
        theirs.rna_encoder,
        protein_state_cache=states,
        window_length=chunks[0],
        stride=chunks[1],
    )(pairs)
    assert torch.equal(batch_ours["rna_batch"]["input_ids"], batch_theirs["rna_batch"]["input_ids"])
    assert batch_ours["chunk_to_pair"].bincount().max() > 1  # an RNA longer than one window

    # the collaborator's selected checkpoint in both
    checkpoint = torch.load(cfg.evaluate.checkpoint, map_location="cpu", weights_only=True)
    load_trainable_state(ours, cfg.evaluate.checkpoint)
    theirs.load_state_dict(checkpoint["trainable_state_dict"], strict=False)
    ours.eval(), theirs.eval()
    with torch.inference_mode():
        assert torch.equal(margins_ours(ours, batch_ours), margins_theirs(theirs, batch_theirs))

    # three optimizer steps from that state, dropout on
    labels = batch_ours["pair_labels"].float()
    losses = []
    for model, margins, batch in (
        (ours, margins_ours, batch_ours),
        (theirs, margins_theirs, batch_theirs),
    ):
        torch.manual_seed(cfg.train.seed)
        model.train()
        optimizer = torch.optim.AdamW(trainable(model).values(), lr=cfg.train.lr)
        for _ in range(3):
            loss = torch.nn.functional.binary_cross_entropy_with_logits(
                margins(model, batch), labels
            )
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
            losses.append(loss.item())
    assert losses[:3] == losses[3:]
    assert all(torch.equal(p, trainable(theirs)[name]) for name, p in trainable(ours).items())


@pytest.mark.coral_rna_fm
def test_a_checkpoint_of_another_model_is_refused(cfg, tmp_path) -> None:
    from src.coral_pipeline.train_rna_fm import load_trainable_state

    model = rna_fm.build_rna_fm_coral(torch.nn.Linear(2, 2), 640, 768, 2)
    state = {name: p.detach() for name, p in trainable(model).items()}
    state.pop("classifier.bias")
    torch.save({"trainable_state_dict": state}, tmp_path / "epoch-1.pt")
    with pytest.raises(ValueError, match="classifier.bias"):
        load_trainable_state(model, tmp_path / "epoch-1.pt")
