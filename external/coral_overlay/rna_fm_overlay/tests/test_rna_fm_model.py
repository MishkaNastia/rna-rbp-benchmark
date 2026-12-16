"""Tests for the standalone RNA-FM CORAL model variant."""

import sys
import unittest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import SimpleNamespace

import torch

ROOT = Path(__file__).resolve().parents[1]
SPEC = spec_from_file_location("coral_rna_fm_model", ROOT / "src" / "coral" / "rna_fm_model.py")
assert SPEC is not None and SPEC.loader is not None
MODULE = module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)
RNAFMCoral = MODULE.RNAFMCoral


class FakeRNAEncoder(torch.nn.Module):
    def forward(self, input_ids, attention_mask):
        del attention_mask
        return torch.nn.functional.one_hot(input_ids % 4, num_classes=4).float()


class FakeProteinEncoder(torch.nn.Module):
    def __init__(self) -> None:
        super().__init__()
        self.calls = 0

    def forward(self, input_ids, attention_mask):
        self.calls += 1
        del attention_mask
        states = torch.nn.functional.one_hot(input_ids % 3, num_classes=3).float()
        return SimpleNamespace(last_hidden_state=states)


class FakeCrossEncoder(torch.nn.Module):
    def forward(self, *, rna_feats, rna_attention_mask, protein_feats, protein_attention_mask):
        del rna_attention_mask, protein_attention_mask
        return rna_feats, protein_feats


class FakePooler(torch.nn.Module):
    def forward(self, rna_states, rna_mask, protein_states, protein_mask):
        del rna_mask, protein_mask
        return rna_states.mean(dim=1) + protein_states.mean(dim=1)


class RNAFMCoralTests(unittest.TestCase):
    def make_model(self) -> RNAFMCoral:
        return RNAFMCoral(
            rna_encoder=FakeRNAEncoder(),
            protein_encoder=FakeProteinEncoder(),
            protein_hidden_size=3,
            coral_hidden_size=4,
            cross_encoder=FakeCrossEncoder(),
            pooler=FakePooler(),
        )

    def test_variant_outputs_pair_logits_and_margin(self) -> None:
        model = self.make_model()
        rna = {"input_ids": torch.tensor([[1, 2], [3, 0]]), "attention_mask": torch.ones(2, 2)}
        protein = {"input_ids": torch.tensor([[1, 2], [0, 1]]), "attention_mask": torch.ones(2, 2)}
        logits = model(rna, protein)
        self.assertEqual(logits.shape, (2, 2))
        torch.testing.assert_close(model.interaction_logit(rna, protein), logits[:, 1] - logits[:, 0])
        logits.sum().backward()
        self.assertIsNotNone(model.classifier.weight.grad)
        self.assertIsNotNone(model.protein_projection.weight.grad)

    def test_variant_requires_complete_batches(self) -> None:
        with self.assertRaisesRegex(ValueError, "RNA batch"):
            self.make_model()({}, {"input_ids": torch.ones(1, 1), "attention_mask": torch.ones(1, 1)})

    def test_cached_protein_states_bypass_frozen_protein_encoder(self) -> None:
        model = self.make_model()
        protein_encoder = model.protein_encoder
        rna = {"input_ids": torch.tensor([[1, 2]]), "attention_mask": torch.ones(1, 2)}
        protein = {"attention_mask": torch.ones(1, 3)}
        logits = model(rna, protein, protein_hidden_states=torch.ones(1, 3, 3))
        self.assertEqual(logits.shape, (1, 2))
        self.assertEqual(protein_encoder.calls, 0)


if __name__ == "__main__":
    unittest.main()
