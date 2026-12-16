"""Unit tests for the frozen DNABERT-2 baseline adapter."""

import sys
import importlib.util
from pathlib import Path

import torch
from torch import nn

MODULE_PATH = Path(__file__).resolve().parents[1] / "src" / "coral" / "dnabert2_frozen.py"
SPEC = importlib.util.spec_from_file_location("dnabert2_frozen", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)
FrozenDNABERT2Encoder = MODULE.FrozenDNABERT2Encoder


class FakeDNABERT2(nn.Module):
    def __init__(self):
        super().__init__()
        self.weight = nn.Parameter(torch.ones(1))
        self.training_seen = True

    def output_dim(self):
        return 4

    def tokenize(self, sequences, *, padding, truncation):
        self.sequences = list(sequences)
        return {"input_ids": torch.ones(len(sequences), 3, dtype=torch.long), "attention_mask": torch.ones(len(sequences), 3, dtype=torch.long)}

    def forward(self, input_ids, attention_mask):
        self.training_seen = self.training
        return {"representation": torch.ones(input_ids.shape[0], input_ids.shape[1], 4)}


def test_freezes_source_and_normalizes_u_to_t():
    source = FakeDNABERT2()
    encoder = FrozenDNABERT2Encoder(source, coral_hidden_size=6, max_rna_length=5)
    encoded = encoder.tokenize(["auc"])
    encoder.train()
    states = encoder(**encoded)
    assert source.sequences == ["ATC"]
    assert not source.weight.requires_grad
    assert source.training_seen is False
    assert states.shape == (1, 3, 6)


def test_rejects_overlong_window():
    encoder = FrozenDNABERT2Encoder(FakeDNABERT2(), max_rna_length=3)
    try:
        encoder.tokenize(["ACGT"])
    except ValueError as error:
        assert "exceeds" in str(error)
    else:
        raise AssertionError("expected an overlong sequence to fail")
