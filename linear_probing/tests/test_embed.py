"""Tests of step 2 (token layouts, pooling, site-table check, writing and resuming).

CPU only, without PyTorch, models or real data: tokenizations and encoders are fakes.
"""

from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd
import pytest

from linear_probing import embed as E
from linear_probing import sites as S
from linear_probing.config import load_config
from linear_probing.tokens import bpe_layout, per_nucleotide_layout, pool

LETTERS = {"A": 4, "C": 5, "G": 6, "T": 7}
START, END = 0, 2


def tokenize(seqs):
    """A one-token-per-nucleotide tokenizer: start, letters, end."""
    return np.array([[START] + [LETTERS[c] for c in seq] + [END] for seq in seqs])


# ---------------------------------------------------------------- one token per nucleotide


def test_per_nucleotide_layout_target_and_mask():
    seqs, clips = ["ACGTA", "TTGCA"], [2, 0]
    target, mask = per_nucleotide_layout(tokenize(seqs), seqs, clips, LETTERS, START, END)
    assert target == [3, 1]
    assert mask.tolist() == [[0, 1, 1, 1, 1, 1, 0]] * 2


def test_per_nucleotide_layout_catches_a_shift():
    seqs = ["ACGTA"]
    shifted = tokenize(["CGTAA"])  # tokens one nucleotide off
    with pytest.raises(ValueError, match="is not nucleotide"):
        per_nucleotide_layout(shifted, seqs, [2], LETTERS, START, END)


@pytest.mark.parametrize(
    "ids, seqs, clips, message",
    [
        (tokenize(["ACGTA"])[:, :-1], ["ACGTA"], [2], "token ids"),  # end token cut off
        (tokenize(["ACG", "ACGT"][:1]), ["ACG", "ACGT"], [0, 0], "one length"),
        (np.array([[1, 4, 5, 6, 2]]), ["ACG"], [0], "start token"),
        (tokenize(["ACG"]), ["ACG"], [3], "outside"),
    ],
)
def test_per_nucleotide_layout_rejects(ids, seqs, clips, message):
    with pytest.raises(ValueError, match=message):
        per_nucleotide_layout(ids, seqs, clips, LETTERS, START, END)


# ---------------------------------------------------------------- BPE


def bpe(seq, cuts):
    """Offsets and texts of a BPE tokenization cutting ``seq`` at ``cuts``, with [CLS]/[SEP]."""
    bounds = [0, *cuts, len(seq)]
    spans = [(bounds[i], bounds[i + 1]) for i in range(len(bounds) - 1)]
    return [(0, 0), *spans, (0, 0)], ["[CLS]", *(seq[a:b] for a, b in spans), "[SEP]"]


def test_bpe_layout_finds_the_token_holding_the_site():
    seqs = ["ACGTACGTA", "TTTTGGG"]
    (o1, t1), (o2, t2) = bpe(seqs[0], [2, 5]), bpe(seqs[1], [4])
    target, mask, spans = bpe_layout([o1, o2], [t1, t2], seqs, [3, 6], width=6)
    assert target == [2, 2]  # [CLS]=0, "AC"=1, "GTA"=2 ; [CLS], "TTTT", "GGG"
    assert spans == [(2, 5), (4, 7)]
    assert mask.tolist() == [[0, 1, 1, 1, 0, 0], [0, 1, 1, 0, 0, 0]]  # padding left out


def test_bpe_layout_site_at_a_token_boundary_and_window_end():
    seq = "ACGTACGTA"
    offsets, texts = bpe(seq, [2, 5])
    assert bpe_layout([offsets], [texts], [seq], [5], 5)[2] == [(5, 9)]
    assert bpe_layout([offsets], [texts], [seq], [8], 5)[2] == [(5, 9)]
    assert bpe_layout([offsets], [texts], [seq], [0], 5)[2] == [(0, 2)]


def test_bpe_layout_rejects_text_gap_and_width():
    seq = "ACGTACGTA"
    offsets, texts = bpe(seq, [2, 5])
    wrong = list(texts)
    wrong[2] = "GTT"
    with pytest.raises(ValueError, match="is 'GTT'"):
        bpe_layout([offsets], [wrong], [seq], [3], 5)
    gap = list(offsets)
    gap[2] = (3, 5)
    with pytest.raises(ValueError, match="starts at 3"):
        bpe_layout([gap], [texts], [seq], [3], 5)
    short = offsets[:-2] + [(0, 0)]  # last token missing: window not covered
    with pytest.raises(ValueError, match="cover"):
        bpe_layout([short], [texts[:-2] + ["[SEP]"]], [seq], [3], 5)
    with pytest.raises(ValueError, match="offsets"):
        bpe_layout([offsets], [texts], [seq], [3], 3)


# ---------------------------------------------------------------- pooling


def test_pool_selects_target_and_averages_masked_tokens():
    states = np.arange(2 * 4 * 3, dtype=np.float32).reshape(2, 4, 3)
    mask = np.array([[0, 1, 1, 0], [0, 1, 0, 0]], dtype=np.float32)
    target, mean = pool(states, [2, 1], mask)
    assert np.array_equal(target, states[[0, 1], [2, 1]])
    assert np.allclose(mean[0], states[0, 1:3].mean(0))
    assert np.allclose(mean[1], states[1, 1])


# ---------------------------------------------------------------- config and site table


def test_table_hash_equals_the_site_tables():
    sites = pd.DataFrame(
        {"site_id": ["a", "b"], "seq": ["ACG", "TTA"], "clip_index": [1, 0], "label": [1, 0]}
    )
    assert E.HASH_COLUMNS == S.HASH_COLUMNS
    assert E.table_hash(sites) == S.table_hash(sites)


def write_table(folder, n=5, digest=None):
    """A small site table with its CSV copy and manifest."""
    folder.mkdir(parents=True, exist_ok=True)
    sites = pd.DataFrame(
        {
            "site_id": [f"{i:064x}" for i in range(n)],
            "RBP": "QKI",
            "split": "train",
            "label": [i % 2 for i in range(n)],
            "gene_id": "ENSG1.1",
            "clip_index": 2,
            "seq": ["ACGTA"] * n,
        }
    )
    sites.to_csv(folder / E.SITES_CSV, index=False)
    manifest = {"sites": n, "table_hash": digest or S.table_hash(sites)}
    (folder / "manifest.json").write_text(json.dumps(manifest))
    return sites


def test_read_sites_checks_the_manifest(tmp_path):
    expected = write_table(tmp_path / "ok")
    sites, digest = E.read_sites(tmp_path / "ok")
    assert digest == S.table_hash(expected)
    assert sites["site_id"].tolist() == expected["site_id"].tolist()
    write_table(tmp_path / "bad", digest="0" * 64)
    with pytest.raises(ValueError, match="hash"):
        E.read_sites(tmp_path / "bad")


def test_to_alphabet():
    assert E.to_alphabet(["ACGT"], "RNA") == ["ACGU"]
    assert E.to_alphabet(["ACGT"], "DNA") == ["ACGT"]
    with pytest.raises(ValueError):
        E.to_alphabet(["ACGT"], "protein")


def test_shipped_embed_config_fills_paths():
    cfg = load_config()
    ecfg = E.load_embed_config(cfg)
    assert set(ecfg["models"]) == {"dnabert2", "rna_fm", "rinalmo_mega", "hydra_rna"}
    dims = {name: model["dim"] for name, model in ecfg["models"].items()}
    assert dims == {"dnabert2": 768, "rna_fm": 640, "rinalmo_mega": 640, "hydra_rna": 1024}
    weights = ecfg["models"]["dnabert2"]["weights"]
    assert "{" not in weights and weights.startswith(cfg["paths"]["root"])


# ---------------------------------------------------------------- writing and resuming


class FakeEncoder:
    """Vectors from the window's letters; ``coupling`` makes them depend on the batch."""

    def __init__(self, dim=3, coupling=0.0, fail_at=None, nan_at=None):
        self.dim, self.coupling, self.fail_at, self.nan_at = dim, coupling, fail_at, nan_at
        self.recorded = []

    def encode(self, seqs, clips, rows=None):
        if rows is not None and self.fail_at is not None and self.fail_at in rows:
            raise RuntimeError("time-out")
        base = np.array(
            [[seq.count(c) + clip for c in "ACG"][: self.dim] for seq, clip in zip(seqs, clips)],
            dtype=np.float32,
        )
        target = base + self.coupling * len(seqs)
        if rows is not None:
            self.recorded += rows
            if self.nan_at is not None and self.nan_at in rows:
                target[rows.index(self.nan_at)] = np.nan
        return target, base * 2


SEQS = ["ACGTA", "CCCGA", "GGGTT", "AAAAC", "TTTTT", "ACACA", "GAGAG"]
CLIPS = [0, 1, 2, 3, 4, 0, 1]


def run(tmp_path, encoder, resume=False, batch_size=3, check=0, commit_every=1):
    store = E.EmbeddingStore(tmp_path, len(SEQS), 3, {"model": "fake"}, resume=resume)
    stats = E.embed_sites(
        encoder, SEQS, CLIPS, store, batch_size, check, commit_every, log=lambda _: None
    )
    return store, stats


def test_embed_sites_writes_every_row_in_order(tmp_path):
    encoder = FakeEncoder()
    store, stats = run(tmp_path, encoder, check=1)
    expected = encoder.encode(SEQS, CLIPS)
    assert np.array_equal(np.load(tmp_path / "target.npy"), expected[0])
    assert np.array_equal(np.load(tmp_path / "mean.npy"), expected[1])
    assert stats["rows_encoded"] == 7 and stats["check_windows"] == 3
    assert stats["check_max_abs_diff"] == {"target": 0.0, "mean": 0.0}
    assert sorted(encoder.recorded) == list(range(7))  # check runs are not recorded
    assert store.nonfinite() == {"target": 0, "mean": 0}
    assert json.loads((tmp_path / "progress.json").read_text())["rows_done"] == 7


def test_batch_dependence_shows_in_the_check(tmp_path):
    _, stats = run(tmp_path, FakeEncoder(coupling=0.5), check=2)
    assert stats["check_max_abs_diff"]["target"] == pytest.approx(1.0)  # 0.5 * (3 - 1)
    assert stats["check_max_abs_diff"]["mean"] == 0.0


def test_resume_gives_the_same_arrays(tmp_path):
    with pytest.raises(RuntimeError):
        run(tmp_path / "cut", FakeEncoder(fail_at=4))
    assert json.loads((tmp_path / "cut" / "progress.json").read_text())["rows_done"] == 3
    with pytest.raises(FileExistsError):
        run(tmp_path / "cut", FakeEncoder())
    encoder = FakeEncoder()
    store, stats = run(tmp_path / "cut", encoder, resume=True)
    assert store.rows_done == 7 and stats["rows_encoded"] == 4
    assert sorted(encoder.recorded) == [3, 4, 5, 6]
    run(tmp_path / "whole", FakeEncoder())
    for name in ("target", "mean"):
        assert np.array_equal(
            np.load(tmp_path / "cut" / f"{name}.npy"), np.load(tmp_path / "whole" / f"{name}.npy")
        )


def test_resume_refuses_another_run(tmp_path):
    with pytest.raises(RuntimeError):
        run(tmp_path, FakeEncoder(fail_at=4))
    with pytest.raises(ValueError, match="another run"):
        E.EmbeddingStore(tmp_path, len(SEQS), 3, {"model": "other"}, resume=True)


def test_nonfinite_vectors_stop_the_run(tmp_path):
    with pytest.raises(ValueError, match="not finite"):
        run(tmp_path, FakeEncoder(nan_at=5))


def test_wrong_shape_stops_the_run(tmp_path):
    with pytest.raises(ValueError, match="shape"):
        run(tmp_path, FakeEncoder(dim=2))


class SlowAloneEncoder(FakeEncoder):
    """Fast in batches, slow one window at a time (like a GPU)."""

    def encode(self, seqs, clips, rows=None):
        if len(seqs) == 1 and rows is None:
            time.sleep(0.02)
        return super().encode(seqs, clips, rows)


def test_speed_leaves_out_the_check(tmp_path):
    _, stats = run(tmp_path, SlowAloneEncoder(), check=1)
    assert stats["check_seconds"] >= 0.06 - 0.01  # 3 windows alone, rounded to 0.1 s
    assert stats["windows_per_second"] > 4 / 0.06  # the 4 rows after the first batch
