"""Tests for the dependency-light Hugging Face RNA-FM source wrapper."""

import sys
import types
import unittest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = types.ModuleType("coral")
PACKAGE.__path__ = [str(ROOT / "src" / "coral")]
sys.modules.setdefault("coral", PACKAGE)
SPEC = spec_from_file_location("coral.rna_fm_hf", ROOT / "src" / "coral" / "rna_fm_hf.py")
assert SPEC is not None and SPEC.loader is not None
MODULE = module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)
HuggingFaceRNAFMSource = MODULE.HuggingFaceRNAFMSource


class FakeTokenizer:
    def __call__(self, sequences, *, padding, truncation, return_tensors):
        self.options = (padding, truncation, return_tensors)
        return {"input_ids": torch.ones(len(sequences), 4, dtype=torch.long),
                "attention_mask": torch.ones(len(sequences), 4, dtype=torch.long), "unused": None}


class FakeBackbone(torch.nn.Module):
    def __init__(self) -> None:
        super().__init__()
        self.config = types.SimpleNamespace(hidden_size=640, max_position_embeddings=1026)

    def forward(self, *, input_ids, attention_mask):
        del attention_mask
        return types.SimpleNamespace(last_hidden_state=torch.ones(*input_ids.shape, 640))


class HuggingFaceRNAFMSourceTests(unittest.TestCase):
    def test_normalizes_tokenizer_and_model_outputs(self) -> None:
        source = HuggingFaceRNAFMSource(FakeBackbone(), FakeTokenizer())
        tokens = source.tokenize(["AUG"], padding=True, truncation=False)
        self.assertEqual(set(tokens), {"input_ids", "attention_mask"})
        self.assertEqual(source.output_dim(), 640)
        self.assertEqual(source(**tokens)["representation"].shape, (1, 4, 640))


if __name__ == "__main__":
    unittest.main()
