"""RNA-FM context experiment (``src/coral_pipeline/rna_fm_context.py``) on a small random model.

Needs PyTorch and the CORAL clone (skipped without them); no RNA-FM, checkpoint or real data:
a character encoder with a convolution stands in for RNA-FM, so a nucleotide's state depends on
its neighbours, as in RNA-FM.
"""

from __future__ import annotations

import json
import types

import pytest

torch = pytest.importorskip("torch")

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from torch.testing import assert_close

from src.config import load_config
from src.coral_pipeline.loading import add_coral_repo
from src.data.pipeline import process_file
from src.data.windows import extract_window
from tests.helpers import DATA_OVERRIDES, SEQS, write_split_file

CFG = load_config("coral_rna_fm_context", ["model.device=cpu"])
try:
    add_coral_repo(CFG.model.repo)
    from src.coral_pipeline import rna_fm, rna_fm_context
except Exception as error:  # noqa: BLE001 - any failure means the clone is unusable here
    pytest.skip(f"the CORAL clone is not importable: {error}", allow_module_level=True)

PROTEIN_HIDDEN, CORAL_HIDDEN = 16, 48


class CharEncoder(torch.nn.Module):
    """Stands in for RNA-FM: ``<cls>``, one token per nucleotide, ``<eos>``, then a convolution."""

    tokenizer = types.SimpleNamespace(cls_token_id=1, eos_token_id=2)

    def __init__(self) -> None:
        super().__init__()
        self.embedding = torch.nn.Embedding(7, CORAL_HIDDEN)
        self.mix = torch.nn.Conv1d(CORAL_HIDDEN, CORAL_HIDDEN, 3, padding=1)

    def tokenize(self, sequences):
        rows = [[1, *("ACGU".index(c) + 3 for c in s.replace("T", "U")), 2] for s in sequences]
        width = max(map(len, rows))
        ids = torch.tensor([row + [0] * (width - len(row)) for row in rows])
        return {"input_ids": ids, "attention_mask": (ids != 0).long()}

    def forward(self, input_ids, attention_mask):
        return self.mix(self.embedding(input_ids).transpose(1, 2)).transpose(1, 2)


@pytest.fixture(scope="module")
def model():
    torch.manual_seed(0)
    return rna_fm.build_rna_fm_coral(CharEncoder(), PROTEIN_HIDDEN, CORAL_HIDDEN, 2).eval()


def protein() -> dict[str, torch.Tensor]:
    """Saved states of a protein of 4 residues between ``<cls>`` and ``<eos>``."""
    return {
        "last_hidden_state": torch.randn(
            6, PROTEIN_HIDDEN, generator=torch.Generator().manual_seed(1)
        ),
        "input_ids": torch.arange(6),
        "attention_mask": torch.ones(6, dtype=torch.long),
        "special_tokens_mask": torch.tensor([1, 0, 0, 0, 0, 1]),
    }


def test_slices_are_the_windows_prepare_makes_at_the_slice_length() -> None:
    gene = "".join(np.random.default_rng(0).choice(list("ACGT"), 40))
    for position in range(len(gene)):
        window, clip_index = extract_window(gene, position, 7)  # shifted at the gene ends
        (start,) = rna_fm_context.slice_starts([window], [clip_index], 5)
        assert window[start : start + 5] == extract_window(gene, position, 2)[0]
    with pytest.raises(ValueError, match="shorter"):
        rna_fm_context.slice_starts(["ACG"], [1], 5)


def test_scores_are_the_model_on_the_cut_and_on_the_slice_encoded_alone(model) -> None:
    sites = [extract_window(SEQS["g1"], position, 3) for position in range(20)]
    windows = [window for window, _ in sites]
    starts = rna_fm_context.slice_starts(windows, [clip for _, clip in sites], 3)
    scores = rna_fm_context.score_sites(model, windows, starts, protein(), 3, batch_size=6)

    count, states, mask = len(windows), protein()["last_hidden_state"], protein()["attention_mask"]
    states, mask = states.expand(count, -1, -1), mask.expand(count, -1)
    encoder = model.rna_encoder
    with torch.inference_mode():
        tokens = encoder.tokenize(windows)
        whole = model(tokens, mask, states)  # the original forward
        encoded = encoder(**tokens)
        cut = torch.stack([encoded[row, 1 + start : 4 + start] for row, start in enumerate(starts)])
        pieces = [window[start : start + 3] for window, start in zip(windows, starts, strict=True)]
        alone = encoder(**encoder.tokenize(pieces))[:, 1:-1]
        ones = torch.ones(count, 3, dtype=torch.long)
        for arm, arm_states in (("context", cut), ("window", alone)):
            logits, (rna_to_protein, protein_to_rna) = model.head(
                arm_states, ones, mask, states, output_attentions=True
            )
            assert_close(torch.from_numpy(scores[f"{arm}_margin"]), logits[:, 1] - logits[:, 0])
            residue_queries = protein_to_rna[:, -1, :, 1:5].mean(2)  # [sites, heads, slice]
            assert_close(torch.from_numpy(scores[f"{arm}_protein_to_rna"]), residue_queries)
            nucleotide_queries = rna_to_protein[:, -1, :, :, 1:5].mean(
                2
            )  # [sites, heads, residues]
            assert_close(torch.from_numpy(scores[f"{arm}_rna_to_protein"]), nucleotide_queries)
    assert_close(torch.from_numpy(scores["whole_window_margin"]), whole[:, 1] - whole[:, 0])
    assert not np.allclose(scores["context_margin"], scores["window_margin"])  # context matters

    with pytest.raises(ValueError, match="one length"):
        rna_fm_context.score_sites(model, ["ACGTACG", "ACGTAC"], np.array([0, 0]), protein(), 3, 2)


def read_arm(folder, arm: str) -> pd.DataFrame:
    return pq.read_table(folder / arm).to_pandas()


def test_predict_context_writes_both_arms_resumes_and_refuses_other_settings(
    model, tmp_path, monkeypatch
) -> None:
    clip_dir = tmp_path / "clip_processed"
    source = write_split_file(clip_dir, "eCLIP_HepG2", "AUH", 1, "train")
    write_split_file(clip_dir, "eCLIP_HepG2", "QKI", 1, "train", shift=50)
    checkpoint = tmp_path / "epoch-4.pt"
    checkpoint.write_bytes(b"weights")
    settings = [f"paths.root={tmp_path}", *DATA_OVERRIDES, "data.length=7", "model.device=cpu"]
    settings += [
        "context.slice_length=3",
        "context.batch_size=4",
        f"context.checkpoint={checkpoint}",
    ]
    cfg = load_config("coral_rna_fm_context", [*settings, "context.rows_per_shard=2"])
    monkeypatch.setattr(rna_fm_context, "load_context_model", lambda cfg: model)
    monkeypatch.setattr(rna_fm_context, "load_protein_states", lambda *args: protein())
    monkeypatch.setattr(rna_fm_context, "_git_commit", lambda repo: "test")
    stub = types.SimpleNamespace(from_pretrained=lambda name: None)
    monkeypatch.setattr(rna_fm_context, "AutoTokenizer", stub)

    folders = rna_fm_context.predict_context(cfg)
    root = tmp_path / "predictions/coral_rna_fm/eclip_context_l7_train/HepG2"
    assert folders == [root / "AUH/rep1", root / "QKI/rep1"]
    with pd.option_context("future.infer_string", True):
        sites = process_file(source, 3, drop_columns=list(cfg.preprocessing.drop_columns)).sites
        slices = process_file(source, 1, drop_columns=list(cfg.preprocessing.drop_columns)).sites
    context, window = read_arm(folders[0], "context"), read_arm(folders[0], "window")
    assert context["site_id"].tolist() == window["site_id"].tolist() == sites["site_id"].tolist()
    assert (context["seq"] == sites["seq"]).all() and (window["label"] == sites["label"]).all()
    # the slice of each window is the window prepare makes at the slice length
    cut = [
        seq[start : start + 3]
        for seq, start in zip(context["seq"], context["slice_start"], strict=True)
    ]
    assert cut == slices.set_index("site_id").loc[context["site_id"], "seq"].tolist()
    assert (context["clip_index"] - context["slice_start"] == context["slice_clip_index"]).all()

    expected = rna_fm_context.score_sites(
        model, sites["seq"].tolist(), context["slice_start"].to_numpy(), protein(), 3, 4
    )
    for arm, table in (("context", context), ("window", window)):
        assert_close(table["margin"].to_numpy(), expected[f"{arm}_margin"])
        assert_close(
            table["interaction_probability"].to_numpy(),
            1 / (1 + np.exp(-expected[f"{arm}_margin"])),
        )
        profiles = np.stack(table["protein_to_rna_profile"].to_list())
        assert_close(
            profiles, expected[f"{arm}_protein_to_rna"].reshape(len(table), -1).astype(np.float16)
        )
        assert (table["rna_token_count"] == 3).all() and (table["protein_token_count"] == 4).all()
    assert_close(context["whole_window_margin"].to_numpy(), expected["whole_window_margin"])
    assert "whole_window_margin" not in window
    schema = pq.read_schema(folders[0] / "window" / "part-000000.parquet")
    assert schema.field("rna_to_protein_profile").type == pa.list_(pa.float16())

    # a stopped run continues after its last finished shard
    for name in (
        "context/part-000001.parquet",
        "window/part-000001.parquet",
        "processed_shards/part-000001.done",
        "complete.json",
    ):
        (folders[0] / name).unlink()
    kept = (folders[0] / "context/part-000000.parquet").stat().st_mtime_ns
    rna_fm_context.predict_context(cfg)
    assert (folders[0] / "context/part-000000.parquet").stat().st_mtime_ns == kept
    assert read_arm(folders[0], "context").equals(context)

    # finished files are skipped without loading the model, also with another shard size (it
    # does not change a result), but refused with another result setting
    monkeypatch.setattr(rna_fm_context, "load_context_model", lambda cfg: pytest.fail("loaded"))
    assert rna_fm_context.predict_context(cfg) == folders
    shards = load_config("coral_rna_fm_context", [*settings, "context.rows_per_shard=5"])
    assert rna_fm_context.predict_context(shards) == folders
    variant = load_config("coral_rna_fm_context", [*settings, "context.profile_dtype=float32"])
    with pytest.raises(ValueError, match="profile_dtype"):
        rna_fm_context.predict_context(variant)
    # score_file applies the same rule by itself (no model: scoring would fail)
    saved = json.loads((folders[0] / "metadata.json").read_text())["settings"]
    names = ("checkpoint", "checkpoint_sha256", "rna_fm", "rna_fm_revision", "coral_commit")
    provenance = {name: saved[name] for name in (*names, "protein_encoder", "versions")}
    assert rna_fm_context.score_file(shards, None, None, source, provenance) == folders[0]
    with pytest.raises(ValueError, match="profile_dtype"):
        rna_fm_context.score_file(variant, None, None, source, provenance)
    # every setting that decides the scores is compared, the checkpoint by its content
    for extra in (
        "context.slice_length=5",
        "context.autocast=bfloat16",
        "model.rna_fm=other",
        "model.rna_fm_revision=other",
        "model.protein_encoder=other",
    ):
        name = extra.split("=")[0].split(".")[1]
        with pytest.raises(ValueError, match=rf"other \['{name}'\]"):
            rna_fm_context.predict_context(load_config("coral_rna_fm_context", [*settings, extra]))
    checkpoint.write_bytes(b"other weights")
    with pytest.raises(ValueError, match=r"other \['checkpoint_sha256'\]"):
        rna_fm_context.predict_context(cfg)
    checkpoint.write_bytes(b"weights")
    (folders[1] / "complete.json").unlink()
    monkeypatch.setattr(rna_fm_context, "load_context_model", lambda cfg: model)
    other = load_config(
        "coral_rna_fm_context", [*settings, "context.rows_per_shard=3", "context.file_index=1"]
    )
    with pytest.raises(ValueError, match="rows_per_shard"):
        rna_fm_context.predict_context(other)
    with pytest.raises(IndexError):
        rna_fm_context.predict_context(
            load_config("coral_rna_fm_context", [*settings, "context.file_index=2"])
        )
