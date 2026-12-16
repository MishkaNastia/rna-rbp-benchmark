"""Unit tests for the frozen RNA-FM CORAL adapter without model weights."""

import sys
import unittest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import SimpleNamespace

import torch

ROOT = Path(__file__).resolve().parents[1]
SPEC = spec_from_file_location("coral_rna_fm", ROOT / "src" / "coral" / "rna_fm.py")
assert SPEC is not None and SPEC.loader is not None
MODULE = module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)
FrozenRNAFMEncoder = MODULE.FrozenRNAFMEncoder


class FakeRNAFM(torch.nn.Module):
    def __init__(self, *, max_positions: int = 1026) -> None:
        super().__init__()
        self.backbone = torch.nn.Linear(1, 1)
        self.backbone.embed_positions = SimpleNamespace(max_positions=max_positions)
        self.weight = torch.nn.Parameter(torch.ones(1))
        self.sequences: list[str] = []

    def output_dim(self) -> int:
        return 640

    def tokenize(self, sequences, *, padding: bool, truncation: bool):
        self.sequences = list(sequences)
        self.asserted = (padding, truncation)
        tokens = torch.ones((len(sequences), max(map(len, sequences)) + 2), dtype=torch.long)
        return {"input_ids": tokens, "attention_mask": torch.ones_like(tokens)}

    def forward(self, input_ids, attention_mask):
        del attention_mask
        return {"representation": torch.ones((*input_ids.shape, 640), device=input_ids.device)}


class FrozenRNAFMEncoderTests(unittest.TestCase):
    def test_freezes_backbone_normalizes_rna_and_projects(self) -> None:
        rna_fm = FakeRNAFM()
        encoder = FrozenRNAFMEncoder(rna_fm)
        self.assertFalse(rna_fm.weight.requires_grad)
        tokens = encoder.tokenize(["aTg"])
        self.assertEqual(rna_fm.sequences, ["AUG"])
        self.assertEqual(rna_fm.asserted, (True, False))

        output = encoder(**tokens)
        self.assertEqual(output.shape, (1, 5, 768))
        output.sum().backward()
        self.assertIsNotNone(encoder.projection.weight.grad)
        self.assertIsNone(rna_fm.weight.grad)

    def test_keeps_rna_fm_in_eval_mode(self) -> None:
        rna_fm = FakeRNAFM()
        encoder = FrozenRNAFMEncoder(rna_fm)
        encoder.train()
        self.assertFalse(rna_fm.training)
        self.assertTrue(encoder.projection.training)

    def test_rejects_rnas_above_checkpoint_limit(self) -> None:
        encoder = FrozenRNAFMEncoder(FakeRNAFM())
        with self.assertRaisesRegex(ValueError, "1024"):
            encoder.tokenize(["A" * 1025])


if __name__ == "__main__":
    unittest.main()
